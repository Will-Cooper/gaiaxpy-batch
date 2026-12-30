# coding: utf-8
"""
Batch downloading of Gaia DR3 or DR4 XP spectra, calibrated (or converted) with GaiaXPy.

GaiaXPy sends every source ID it is given to the Gaia archive in a single DataLink request, logging in each time,
and the archive limits each request to 50 (anonymous) or 5000 (logged in) source IDs.
This script downloads the mean XP spectra with astroquery in chunks, in parallel threads that each log in once,
retries server-side failures with increasing waits, and passes the downloaded coefficients to GaiaXPy.
The spectra are saved to csv and (optionally) per-object fits/txt files.
gaiaxpy-batch mcp runs the MCP server, for AI assistants (see gaiaxpy_batch_mcp.py).
With --epoch it saves the DR4 epoch spectra instead, uncalibrated, as one parquet table with a row per transit.
"""
import argparse
from collections import Counter
from concurrent.futures import Future, ThreadPoolExecutor
from contextlib import contextmanager, redirect_stdout
from functools import partial
from getpass import getpass
from io import BytesIO, StringIO
import json
import logging
import os
import queue
import re
import shutil
import signal
import socket
import sys
import tempfile
import threading
import time
from types import SimpleNamespace
from typing import Callable, Dict, Iterator, List, Optional, Set, Tuple, Union
from urllib.request import Request, urlopen

from astropy.io import fits
from astropy.table import Table
from astroquery import log as astroquery_log
import gaiaxpy
from gaiaxpy import calibrate, convert, pwl_range, pwl_to_wl, wl_to_pwl
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
from tqdm import tqdm

with redirect_stdout(sys.stderr):  # importing it prints the archive's notices, and stdout may be an MCP connection
    from astroquery.gaia import GaiaClass

__version__ = '2.2.0'  # the single source of the version, read by pyproject.toml

log = logging.getLogger('gaiaxpy_batch')

SAMPLING_FUNCTIONS = ('linspace', 'arange', 'geomspace')
DEFAULT_PWL = np.linspace(0, 60, 600)  # default pseudo-wavelength sampling of gaiaxpy.convert
WL_LIMITS = (330., 1050.)  # absolute wavelength [nm] limits accepted by gaiaxpy.calibrate

# Gaia archive user quotas: https://www.cosmos.esa.int/web/gaia-users/archive/collaborate#GaiaArchiveUserQuotas
ANONYMOUS_CHUNKSIZE = 50  # DataLink sources per request, anonymous
LOGGED_IN_CHUNKSIZE = 1000  # the logged in quota is 5000, but smaller requests lose less when one fails
LOGGED_IN_MAX_WORKERS = 5  # active jobs allowed per registered user
RETRIES = 3  # retries of a request after a server-side failure
RETRY_DELAY = 30.  # seconds to wait before the first retry, doubled for each one after
TIMEOUT = 900.  # seconds without a response before a connection is given up
ABORT_AFTER = 3  # chunks in a row failing every retry before the archive is taken to be unavailable

# DataLink retrieval types of the mean XP spectra, as in GaiaXPy 3's gaiaxpy.core.server (not imported: internal)
RETRIEVAL_TYPES = {'dr3': 'XP_CONTINUOUS', 'dr4': 'MEAN_SPECTRUM_XP'}
EPOCH_RETRIEVAL_TYPE = 'EPOCH_SPECTRUM_XP'  # DR4 only
EPOCH_ARRAYS = {f'{band}_{name}': pa.list_(dtype) for band in ('bp', 'rp') for name, dtype in (  # array columns
    ('pseudo_wavelength', pa.float32()), ('flux', pa.float32()), ('flux_error', pa.float32()),
    ('masked_samples', pa.int16()))}
EPOCH_CHUNKSIZE = 5  # the archive takes about 25 s per source for epoch spectra, and drops long requests
EPOCH_BYTES = 160_000  # per source in the epoch table, measured (about 90 transits)
DEFAULT_RELEASE = 'dr4'
GAIA_SERVER = 'https://gea.esac.esa.int/'
# DR4 bulk XP files: 139567 parquet files of ~13000 sources each, in source_id order (21 TB)
BULK_CDN = 'https://cdn.gea.esac.esa.int/'
BULK_LISTING = 'https://gaia-dr4.eu-1.cdn77-storage.com/'  # the listing service behind the CDN's file browser
BULK_PREFIX = 'Gaia/gdr4/Spectroscopy/XpContinuousMeanSpectrum/data/'
VOTABLE_EXTENSIONS = ('.vot', '.xml')
TABLE_KEYS = {'release': 'RELEASE', 'gaiaxpy': 'GAIAXPY', 'flux_unit': 'FLUXUNIT', 'xpmode': 'XPMODE'}  # fits keys

ID_PATTERN = re.compile(r'^\s*(?:Gaia\s*)?(?:(DR\d)\s*)?(\d{1,19})\s*$', re.IGNORECASE)  # 123 or Gaia DR4 123
UNSAFE_PATTERN = re.compile(r'[^\w.+-]+')  # characters replaced by _ in file names
LIMIT_PATTERN = re.compile(r'Maximum number of Source Ids reached \(max: (\d+)')  # archive's request size error
STATUS_PATTERN = re.compile(r'\b(?:HTTP Error|Error|status code)\s*:?\s*(\d{3})\b', re.IGNORECASE)
FATAL_ERRORS = (AttributeError, ImportError, NameError, TypeError)  # bugs, not archive failures: no point retrying

# reasons given in the failed csv
NO_XP = 'no XP spectrum'
DOWNLOAD_FAILED = 'download failed'
NOT_ATTEMPTED = 'not attempted'  # the downloads were stopped (archive unavailable, or interrupted)
CALIBRATION_FAILED = 'calibration failed'
INVALID_ID = 'invalid source ID'
INCOMPLETE = (DOWNLOAD_FAILED, NOT_ATTEMPTED)  # reasons worth trying again later

# options of the mean spectra that mean nothing for the epoch spectra
MEAN_ONLY_OPTIONS = ('sampling', 'truncate', 'outputstyle', 'table', 'namecol', 'uncalibrated', 'xp', 'bulk')

DEFAULT_POINTS = {'dr3': 343, 'dr4': 685}  # wavelengths of GaiaXPy's default calibrate sampling
CSV_BYTES = 16  # per flux or flux error value in a csv, measured
FILE_BYTES = {'fits': 8 * 3, 'txt': 25 * 3}  # per wavelength in a per-object file, plus FILE_OVERHEAD
FILE_OVERHEAD = 8192  # bytes per per-object file (fits headers, disk blocks)


def parse_sampling(func: str, start: float, end: float, step: float) -> np.ndarray:
    """Wavelength sampling [nm] from linspace/geomspace (step = number of points) or arange (step in nm)"""
    if func not in SAMPLING_FUNCTIONS:
        raise ValueError(f'Sampling function must be one of {SAMPLING_FUNCTIONS}, not {func!r}')
    start, end, step = float(start), float(end), float(step)
    if func == 'arange':
        return np.arange(start, end, step)
    return getattr(np, func)(start, end, int(step))


def sysargs(argv: Optional[List[str]] = None) -> argparse.Namespace:
    """Command line arguments, named as the keywords of batch"""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('-f', '--filename', required=True, metavar='Filename',
                        help='Input CSV or VOTable (.vot, .xml) file containing the Gaia Source IDs')
    parser.add_argument('-r', '--release', type=str.lower, choices=tuple(RETRIEVAL_TYPES), default=DEFAULT_RELEASE,
                        help=f'Gaia data release to download the spectra from (default: {DEFAULT_RELEASE})')
    parser.add_argument('-s', '--sampling', nargs=4, metavar=('numpy function', 'start', 'end', 'step'),
                        help='Wavelength [absolute nm] sampling to be retrieved, e.g. "linspace 600 1050 120" '
                             f'(functions: {", ".join(SAMPLING_FUNCTIONS)})')
    parser.add_argument('-t', '--truncate', action='store_true',
                        help='Use only the basis functions GaiaXPy recommends for each source (smoother, less noisy '
                             'spectra)')
    parser.add_argument('-o', '--outputstyle', choices=('fits', 'txt'),
                        help='Output of produced spectra (default: None)')
    parser.add_argument('--table', choices=('parquet', 'fits'),
                        help='Save the spectra as one parquet or fits table (float32, one row per source) instead '
                             'of the full and cut csvs: much smaller and quicker to read for long lists')
    parser.add_argument('-i', '--idcolname', default='source_id', metavar='Source ID column name',
                        help='Name of the column relating to the Gaia Source ID')
    parser.add_argument('-n', '--namecol', metavar='Object name column name',
                        help='Name of the column relating to the object name (for saving spectra, '
                             'default: Gaia<release>_<source_id>, e.g. GaiaDR4_<source_id>)')
    parser.add_argument('-u', '--uncalibrated', action='store_true',
                        help='Get the internally calibrated BP or RP spectrum (gaiaxpy.convert, electron/s) '
                             'instead of the calibrated one (gaiaxpy.calibrate, W m-2 nm-1)')
    parser.add_argument('-x', '--xp', type=str.upper, choices=('BP', 'RP'),
                        help='With -u, which spectrum: BP or RP (default: RP)')
    parser.add_argument('-c', '--chunksize', type=int,
                        help=f'Number of source IDs per archive request (default: {ANONYMOUS_CHUNKSIZE} anonymous, '
                             f'{LOGGED_IN_CHUNKSIZE} logged in, {EPOCH_CHUNKSIZE} with --epoch; the archive allows '
                             f'up to 50 and 5000)')
    parser.add_argument('-w', '--workers', default=4, type=int,
                        help=f'Number of parallel archive requests (default: 4, at most {LOGGED_IN_MAX_WORKERS} '
                             f'when logged in)')
    parser.add_argument('--retries', default=RETRIES, type=int,
                        help=f'Retries of a request after a server-side failure (default: {RETRIES})')
    parser.add_argument('--retry-delay', default=RETRY_DELAY, type=float,
                        help=f'Seconds to wait before the first retry, doubled for each one after '
                             f'(default: {RETRY_DELAY:.0f})')
    parser.add_argument('--timeout', default=TIMEOUT, type=float,
                        help=f'Seconds without a response before a connection is given up (default: {TIMEOUT:.0f})')
    parser.add_argument('--bulk', action='store_true',
                        help='Read the spectra from the DR4 bulk files (21 TB, streamed: about 150 MB per worker '
                             'at a time) instead of asking the archive for them; for long lists. Resumes if run again')
    parser.add_argument('--epoch', action='store_true',
                        help='Download the DR4 epoch spectra (one BP and RP spectrum per transit, as the archive has '
                             'them, not calibrated) to one parquet table with a row per transit, instead of the mean '
                             'spectra. Resumes if run again')
    parser.add_argument('-a', '--anonymous', action='store_true',
                        help='Query the archive without logging in (otherwise uses $GAIA_USERNAME and '
                             '$GAIA_PASSWORD, or prompts)')
    parser.add_argument('-v', '--verbose', action='store_true',
                        help='Print details of every request, login and failure')
    parser.add_argument('--version', action='version',
                        version=f'%(prog)s {__version__} (GaiaXPy {gaiaxpy.__version__})')
    args = parser.parse_args(argv)
    if (args.chunksize is not None and args.chunksize < 1) or args.workers < 1 or args.retries < 0 \
            or args.retry_delay < 0 or args.timeout <= 0:
        parser.error('-c and -w must be at least 1, --retries and --retry-delay at least 0, --timeout above 0')
    if args.epoch:
        unused = [f'--{name}' for name in MEAN_ONLY_OPTIONS if getattr(args, name)]
        if unused:
            parser.error(f'--epoch saves the spectra as the archive has them, so it cannot be used with '
                         f'{", ".join(unused)}')
        if args.release != 'dr4':
            parser.error('--epoch is only available for Gaia DR4 (-r dr4)')
    if args.sampling is not None:
        args.sampling = parse_sampling(*args.sampling)
    return args


def str2float(s: str) -> np.ndarray:
    """An array of the output csv's flux or flux_error column, from its text"""
    return np.array(s.strip('[]').split(), dtype=float)


def get_credentials(username: Optional[str] = None, password: Optional[str] = None,
                    anonymous: bool = False) -> Tuple[Optional[str], Optional[str]]:
    """Gaia archive username and password from the arguments, then $GAIA_USERNAME/$GAIA_PASSWORD, then a prompt"""
    if anonymous:
        return None, None
    try:
        username = username or os.environ.get('GAIA_USERNAME') or input('Gaia archive username: ')
        password = password or os.environ.get('GAIA_PASSWORD') or getpass('Gaia archive password: ')
    except (EOFError, OSError):  # no terminal to ask on, e.g. run with nohup or from a script
        raise ValueError('No Gaia archive credentials: set GAIA_USERNAME and GAIA_PASSWORD, '
                         'or use -a to download anonymously') from None
    return username, password


def get_sampling(sampling: Optional[np.ndarray] = None, uncalibrated: bool = False, xp: Optional[str] = 'RP',
                 release: str = DEFAULT_RELEASE) -> Tuple[Optional[np.ndarray], Optional[np.ndarray]]:
    """
    Validates the wavelength sampling [nm] and returns (wavelengths in GaiaXPy's output order, sampling for GaiaXPy):
    nm for calibrate (both None for GaiaXPy's default), ascending pseudo-wavelength for convert
    """
    if sampling is not None and not len(sampling):
        raise ValueError('The sampling has no points, e.g. arange with a step that is not positive')
    if not uncalibrated:
        if sampling is None:
            return None, None
        wave = np.asarray(sampling, dtype=float)
        if np.any(np.diff(wave) <= 0) or wave[0] < WL_LIMITS[0] or wave[-1] > WL_LIMITS[1]:
            raise ValueError(f'Sampling must be ascending and within {WL_LIMITS[0]:.0f}-{WL_LIMITS[1]:.0f} nm')
        return wave, wave
    xp = (xp or 'RP').upper()
    if xp not in ('BP', 'RP'):
        raise ValueError(f'The spectrum must be BP or RP, not {xp!r}')
    if sampling is None:  # GaiaXPy's default grid, cut to the band's range (GaiaXPy 3 does not extrapolate wavelengths)
        low, high = sorted(pwl_range(xp, release))
        pwl = DEFAULT_PWL[(DEFAULT_PWL >= low) & (DEFAULT_PWL <= high)]
        return pwl_to_wl(xp, pwl, release), pwl
    wave = np.asarray(sampling, dtype=float)
    try:
        pwl = wl_to_pwl(xp, wave, release)
    except ValueError as e:
        raise ValueError(f'Sampling {wave.min():.0f}-{wave.max():.0f} nm is outside the {xp} dispersion relation of '
                         f'Gaia {release.upper()}') from e
    order = np.argsort(pwl)  # BP pseudo-wavelength decreases with wavelength, GaiaXPy needs it ascending
    return wave[order], pwl[order]


def calibrate_wrap(coeffs: pd.DataFrame, **kwargs) -> Tuple[pd.DataFrame, np.ndarray]:
    """GaiaXPy calibrate (or convert, for kwargs xp) of downloaded spectra: (source_id/flux/flux_error, sampling)"""
    sampling = kwargs.get('sampling', None)
    options = dict(truncation=kwargs.get('truncate', False), release=kwargs.get('release', DEFAULT_RELEASE),
                   save_file=False)
    if not kwargs.get('uncalibrated', False):
        dfout, sampling = calibrate(coeffs, sampling=sampling, **options)
    else:
        dfout, sampling = convert(coeffs, sampling=sampling, **options)
        dfout = dfout.loc[dfout.xp == kwargs['xp']].drop(columns='xp')
    return dfout[['source_id', 'flux', 'flux_error']], sampling


class ArchiveError(Exception):
    """An archive request failed on every retry"""


class ArchiveUnavailable(ArchiveError):
    """The archive appears to be down, or the login failed: stop downloading"""


def http_status(e: Exception) -> Optional[int]:
    """HTTP status code in an archive exception's message (astroquery puts it only there), if any"""
    match = STATUS_PATTERN.search(str(e))
    return int(match.group(1)) if match else None


def is_transient(e: Exception) -> bool:
    """
    Whether an archive failure is probably temporary and worth retrying: server errors (HTTP 5xx), timeouts,
    lost sessions and broken responses (e.g. 'File is not a zip file'), rather than a bad request (other HTTP 4xx)
    """
    status = http_status(e)
    return status is None or status >= 500 or status in (401, 403, 408, 429)


def _short(e: Exception) -> str:
    """The first lines of an exception, for log messages, with HTML error pages reduced to their title and message"""
    text = str(e)
    if '<html' in text.lower():  # e.g. Tomcat's "HTTP Status 401 – Unauthorized ... Message Credentials expiration"
        found = [re.search(pattern, text, re.S | re.I) for pattern in (r'<title>(.*?)</title>',
                                                                       r'<b>Message</b>\s*(.*?)</p>')]
        text = ': '.join(match.group(1).strip() for match in found if match) or text.split('<')[0].strip()
    lines = [line for line in text.splitlines() if line.strip()]
    return f'{type(e).__name__}: {" ".join(lines[:2])}'[:200]


class Archive:
    """
    Downloads the mean (or with epoch, the epoch) XP spectra of a Gaia release from the archive with astroquery,
    using one session per thread (each logged in once; username None for anonymous), and retrying server-side
    failures with increasing waits
    """

    def __init__(self, username: Optional[str] = None, password: Optional[str] = None, retries: int = RETRIES,
                 delay: float = RETRY_DELAY, release: str = DEFAULT_RELEASE, epoch: bool = False):
        if retries < 0 or delay < 0:
            raise ValueError(f'retries ({retries}) and delay ({delay}) cannot be negative')
        if release not in RETRIEVAL_TYPES:
            raise ValueError(f'Release must be one of {tuple(RETRIEVAL_TYPES)}, not {release!r}')
        if epoch and release != 'dr4':
            raise ValueError('Epoch XP spectra are only available for Gaia DR4')
        self.release = release
        self.epoch = epoch
        self.username = username
        self.password = password
        self.retries = retries
        self.delay = delay
        self.stop = threading.Event()  # set when the archive is taken to be unavailable, or on Ctrl-C
        self.interrupted = False  # by Ctrl-C
        self._local = threading.local()

    def session(self) -> GaiaClass:
        """The astroquery session of this thread, created (and logged in) on first use"""
        gaia = getattr(self._local, 'gaia', None)
        if gaia is None:
            gaia = GaiaClass(gaia_tap_server=GAIA_SERVER, gaia_data_server=GAIA_SERVER, show_server_messages=False)
            if self.username:
                try:
                    self.retry(lambda: self._login(gaia), 'Login')
                except ArchiveError as e:
                    raise ArchiveUnavailable(f'Could not log in to the Gaia archive as {self.username}: '
                                             f'check the username and password, or the archive status') from e
            self._local.gaia = gaia
        return gaia

    def _login(self, gaia: GaiaClass):
        """Logs a session in, raising if it did not work (astroquery logs login errors rather than raising them)"""
        gaia.login(user=self.username, password=self.password)
        tap = getattr(gaia, '_TapPlus__isLoggedIn', None)  # astroquery internals, None if they change
        data = getattr(getattr(gaia, '_GaiaClass__gaiadata', None), '_TapPlus__isLoggedIn', None)
        if tap is False or data is False:
            raise ConnectionError('Gaia archive login failed')

    def retry(self, func: Callable, what: str):
        """Calls func (described by what, for log messages), retrying while it fails in a way that seems temporary"""
        for attempt in range(self.retries + 1):
            if self.stop.is_set():
                raise ArchiveUnavailable('Stopped, the Gaia archive appears to be unavailable')
            try:
                return func()
            except FATAL_ERRORS + (ArchiveError,):
                raise
            except Exception as e:
                if LIMIT_PATTERN.search(str(e)) or not is_transient(e):
                    raise  # handled by the caller
                if attempt == self.retries:
                    raise ArchiveError(f'{what} failed {attempt + 1} times, lastly with {_short(e)}') from e
                wait = self.delay * 2 ** attempt
                if http_status(e) in (401, 403):  # the session has expired (after about 30 min), log in again now
                    self._local.gaia = None
                    wait = 0.
                log.warning(f'{what} failed ({_short(e)}), retrying in {wait:.0f} s ({attempt + 1}/{self.retries})')
                self.stop.wait(wait)

    def load(self, idlist: List[int]) -> Union[pd.DataFrame, Table, None]:
        """
        Mean XP spectra of the source IDs, downloaded as GaiaXPy does, or their epoch spectra as an astropy table;
        None if none of them have any
        """
        retrieval_type = EPOCH_RETRIEVAL_TYPE if self.epoch else RETRIEVAL_TYPES[self.release]

        def attempt():
            # csv has the arrays as text, which GaiaXPy reads for the mean spectra
            result = self.session().load_data(ids=idlist, format='votable' if self.epoch else 'csv',
                                              data_release=f'Gaia {self.release.upper()}',
                                              data_structure='DATAMODEL_GAIA', retrieval_type=retrieval_type,
                                              avoid_datatype_check=True)
            keys = [key for key in result if key.startswith(retrieval_type)]
            if not keys:
                return None
            return result[keys[0]][0].to_table() if self.epoch else result[keys[0]][0].to_pandas()
        return self.retry(attempt, f'Download of {len(idlist)} sources starting {idlist[0]}')


def epoch_table(table: Table) -> pa.Table:
    """
    The archive's epoch spectra (one row per transit) as an arrow table, sorted by source and transit: the same
    columns, with float arrays as float32 (as the archive has them), and the units and descriptions as metadata.
    A transit without a BP or RP spectrum has empty arrays and null values for it
    """
    fields, arrays = [], []
    for name in table.colnames:
        column = table[name]
        if column.dtype == object:  # an array per transit, typed by name: astropy makes empty ones float64
            if name not in EPOCH_ARRAYS:
                raise ValueError(f'Unexpected array column {name} in the epoch spectra')
            values = [np.ma.filled(value, np.nan) if value.dtype.kind == 'f' else value for value in column]
            if any(np.ma.is_masked(value) for value in values):  # astropy masks NaNs, integers have none
                raise ValueError(f'Missing integers inside the arrays of {name}')
            array = pa.array([np.ma.getdata(value) for value in values], type=EPOCH_ARRAYS[name])
        else:
            array = pa.array(np.ma.getdata(column), mask=np.ma.getmaskarray(column))
        meta = {'unit': str(column.unit or ''), 'description': column.description or ''}
        fields.append(pa.field(name, array.type, metadata={key: value for key, value in meta.items() if value}))
        arrays.append(array)
    return pa.table(arrays, schema=pa.schema(fields)).sort_by([('source_id', 'ascending'),
                                                               ('transit_id', 'ascending')])


Results = Tuple[List[pd.DataFrame], List[np.ndarray], Dict[int, str]]  # spectra, their samplings, failed IDs


def _merge(results: List[Results]) -> Results:
    """Combines the results of several pieces of a chunk"""
    frames, samplings, failed = [], [], {}
    for pieceframes, piecesamplings, piecefailed in results:
        frames.extend(pieceframes)
        samplings.extend(piecesamplings)
        failed.update(piecefailed)
    return frames, samplings, failed


def _calibrate_rows(coeffs: pd.DataFrame, **kwargs) -> Results:
    """Calibrates downloaded spectra, splitting them in half and retrying each half on failure (no new download)"""
    try:
        dfout, sampling = calibrate_wrap(coeffs, **kwargs)
    except FATAL_ERRORS:
        raise
    except Exception as e:
        if len(coeffs) == 1:
            xid = int(coeffs.source_id.iloc[0])
            log.debug(f'Calibration of {xid} failed: {_short(e)}')
            return [], [], {xid: CALIBRATION_FAILED}
        half = (len(coeffs) + 1) // 2
        return _merge([_calibrate_rows(coeffs.iloc[:half], **kwargs), _calibrate_rows(coeffs.iloc[half:], **kwargs)])
    # sources GaiaXPy returned no spectrum for: e.g. the BP spectrum of a source with only an RP one is None
    usable = dfout.flux.map(_usable).astype(bool)
    dfout = dfout[usable]
    returned = set(dfout.source_id.astype(np.int64))
    reason = f'no {kwargs["xp"]} spectrum' if kwargs.get('uncalibrated') else CALIBRATION_FAILED
    failed = {int(xid): reason for xid in coeffs.source_id if int(xid) not in returned}
    return ([dfout, ], [sampling, ], failed) if len(dfout) else ([], [], failed)


def _usable(flux) -> bool:
    """Whether a spectrum returned by GaiaXPy has any values (it is None for a missing band)"""
    if flux is None:
        return False
    arr = np.asarray(flux, dtype=float)
    return arr.ndim == 1 and bool(np.isfinite(arr).any())


def _process(idlist: List[int], archive: Archive, state: dict, pbar: tqdm, handle: Callable) -> Results:
    """
    Downloads a chunk of source IDs and passes it to handle(source IDs, their spectra or None), which returns Results.
    If the archive says the chunk is too large, the chunk is split to the archive's limit and the limit is kept for
    the other chunks. A chunk failing with a bad request is split in half and each half tried again.
    Chunks that fail every retry are given up, and after several in a row the archive is taken to be unavailable.
    state is shared between threads: the archive's limit ('limit'), chunks in a row failing every retry
    ('exhausted'), why the downloads were stopped ('abort') and a lock ('lock')
    """
    def pieces(size: int) -> Results:
        return _merge([_process(idlist[i:i + size], archive, state, pbar, handle)
                       for i in range(0, len(idlist), size)])

    maxids = state['limit']
    if maxids is not None and len(idlist) > maxids:
        return pieces(maxids)
    try:
        spectra = archive.load(idlist)
    except FATAL_ERRORS:
        raise
    except ArchiveUnavailable as e:
        with state['lock']:
            if not archive.stop.is_set():
                archive.stop.set()
                state['abort'] = str(e)
        pbar.update(len(idlist))
        return [], [], dict.fromkeys(idlist, NOT_ATTEMPTED)
    except ArchiveError as e:
        log.error(str(e))
        with state['lock']:
            state['exhausted'] += 1
            if state['exhausted'] >= ABORT_AFTER and not archive.stop.is_set():
                archive.stop.set()
                state['abort'] = (f'{ABORT_AFTER} requests in a row failed every retry, '
                                  f'the Gaia archive appears to be unavailable')
        pbar.update(len(idlist))
        return [], [], dict.fromkeys(idlist, DOWNLOAD_FAILED)
    except Exception as e:
        toomany = LIMIT_PATTERN.search(str(e))
        if toomany and int(toomany.group(1)) < len(idlist):
            maxids = int(toomany.group(1))
            with state['lock']:
                if state['limit'] != maxids:
                    state['limit'] = maxids
                    log.warning(f'The Gaia archive allows {maxids} source IDs per request, using chunks of {maxids}')
            return pieces(maxids)
        # a bad request, perhaps because of one of the source IDs
        log.debug(f'Download of {len(idlist)} sources starting {idlist[0]} failed: {_short(e)}')
        if len(idlist) == 1:
            pbar.update(1)
            return [], [], {idlist[0]: DOWNLOAD_FAILED}
        return pieces((len(idlist) + 1) // 2)
    with state['lock']:
        state['exhausted'] = 0
    results = handle(idlist, spectra)
    pbar.update(len(idlist))
    return results


def _calibrate_chunk(idlist: List[int], coeffs: Optional[pd.DataFrame], **kwargs) -> Results:
    """Calibrates the downloaded spectra (None if there are none) of a chunk of source IDs"""
    if coeffs is None or not len(coeffs):
        return [], [], dict.fromkeys(idlist, NO_XP)
    found = set(coeffs.source_id.astype(np.int64))
    frames, samplings, failed = _calibrate_rows(coeffs, **kwargs)
    failed.update({xid: NO_XP for xid in idlist if xid not in found})
    return frames, samplings, failed


@contextmanager
def _catch_interrupt() -> Iterator[SimpleNamespace]:
    """
    While downloading, Ctrl-C only sets the time of the yielded namespace, for _completed to act on: as an exception
    it could break any lock in use, and hang the script. A second Ctrl-C quits at once, unless it is within a second
    of the first (e.g. timeout sends SIGINT to the process and then to its group)
    """
    interrupt = SimpleNamespace(time=None)

    def handler(signum, frame):
        if interrupt.time is None:
            interrupt.time = time.monotonic()
        elif time.monotonic() - interrupt.time > 1:
            os._exit(130)

    previous = signal.getsignal(signal.SIGINT)
    # signals can only be handled in the main thread, and may be ignored on purpose (e.g. a shell's background job)
    if threading.current_thread() is not threading.main_thread() or previous in (signal.SIG_IGN, None):
        yield interrupt
        return
    signal.signal(signal.SIGINT, handler)
    try:
        yield interrupt
    finally:
        signal.signal(signal.SIGINT, previous)


@contextmanager
def _download_pool(workers: int, archive: Archive) -> Iterator[Tuple[ThreadPoolExecutor, SimpleNamespace]]:
    """
    A thread pool, and the namespace of _catch_interrupt, for _completed. An error inside the context stops the
    downloads: those in progress are not waited for, and the others are not started
    """
    pool = ThreadPoolExecutor(max_workers=workers)
    with _catch_interrupt() as interrupt:
        try:
            yield pool, interrupt
        except BaseException:
            archive.stop.set()
            raise
        finally:
            pool.shutdown(wait=False, cancel_futures=True)


def _completed(futures: List[Future], pool: ThreadPoolExecutor, archive: Archive,
               interrupt: SimpleNamespace) -> Iterator[Future]:
    """
    Yields futures as they finish. On Ctrl-C (see _catch_interrupt) sets archive.interrupted and archive.stop, and
    cancels the futures that have not started
    """
    finished = queue.SimpleQueue()
    for future in futures:
        future.add_done_callback(finished.put)  # called for cancelled ones too
    left = len(futures)
    while left:
        if interrupt.time is not None and not archive.interrupted:
            archive.interrupted = True
            archive.stop.set()
            pool.shutdown(wait=False, cancel_futures=True)
            log.warning(f'Interrupted, waiting for {sum(future.running() for future in futures)} requests in progress '
                        f'to finish (Ctrl-C again to quit without saving)')
        try:
            future = finished.get(timeout=1)
        except queue.Empty:
            continue  # look for an interrupt
        left -= 1
        if not future.cancelled():
            yield future


def _request_chunks(xpids: List[int], archive: Archive, handle: Callable, chunksize: int, workers: int,
                    timeout: float) -> Tuple[Results, Optional[str]]:
    """
    Downloads the source IDs in chunks, in parallel threads, passing each to handle (see _process). Returns the
    combined Results and why the downloads were stopped, if they were.
    While downloading, the working directory is a temporary one (astroquery writes files to it), the socket timeout
    is timeout, and stdout is hidden (GaiaXPy and astroquery print progress bars and raw error pages to it)
    """
    xchunk = [xpids[i:i + chunksize] for i in range(0, len(xpids), chunksize)]
    workers = min(workers, len(xchunk))
    log.info(f'{len(xpids)} sources in {len(xchunk)} chunks of up to {chunksize}, using {workers} workers, '
             f'{"logged in as " + archive.username if archive.username else "anonymously"}')
    state = dict(limit=None, exhausted=0, abort=None, lock=threading.Lock())
    res, samplings, failed = [], [], {}
    oldtimeout = socket.getdefaulttimeout()
    socket.setdefaulttimeout(timeout)  # astroquery connections have no timeout
    # astroquery writes (and deletes, unless killed) a temp_<time> directory in the working directory for every
    # request, so work in a temporary directory instead of the user's
    oldcwd = os.getcwd()
    workdir = tempfile.mkdtemp(prefix='gaiaxpy_batch_')
    os.chdir(workdir)
    try:
        with redirect_stdout(StringIO()), _download_pool(workers, archive) as (pool, interrupt), \
                tqdm(total=len(xpids), desc='Downloading XP spectra', unit='source', file=sys.stderr) as pbar:
            futures = [pool.submit(_process, chunk, archive, state, pbar, handle) for chunk in xchunk]
            for future in _completed(futures, pool, archive, interrupt):
                chunkres, chunksamp, chunkfailed = future.result()
                res.extend(chunkres)
                samplings.extend(chunksamp)
                failed.update(chunkfailed)
    finally:
        socket.setdefaulttimeout(oldtimeout)
        os.chdir(oldcwd)
        shutil.rmtree(workdir, ignore_errors=True)
    if archive.interrupted:
        state['abort'] = 'Interrupted, the remaining sources were not attempted'
    if state['abort']:
        log.error(state['abort'])
    return (res, samplings, failed), state['abort']


def _allowed_workers(workers: int, username: Optional[str]) -> int:
    """The number of parallel requests, within the archive's limit for a logged in user"""
    if username and workers > LOGGED_IN_MAX_WORKERS:
        log.warning(f'The Gaia archive allows {LOGGED_IN_MAX_WORKERS} active jobs per user, '
                    f'using {LOGGED_IN_MAX_WORKERS} workers')
        return LOGGED_IN_MAX_WORKERS
    return workers


def download_xp(xpids: List[int], chunksize: Optional[int] = None, workers: int = 4,
                username: Optional[str] = None, password: Optional[str] = None, retries: int = RETRIES,
                retry_delay: Optional[float] = None, timeout: float = TIMEOUT,
                **kwargs) -> Tuple[pd.DataFrame, np.ndarray, Dict[int, str]]:
    """
    Downloads XP spectra for a list of source IDs in chunks, in parallel threads, and calibrates them with GaiaXPy
    (kwargs: release, sampling, truncate, uncalibrated, xp; retry_delay None for RETRY_DELAY).
    Returns (source_id/flux/flux_error, ascending wavelengths [nm], {source ID: reason} for those without a spectrum)
    """
    xpids = list(dict.fromkeys(int(xid) for xid in xpids))  # unique, keeping order
    if not xpids:
        raise ValueError('No source IDs given')
    kwargs['xp'] = (kwargs.get('xp') or 'RP').upper()
    wave, gaiaxpy_sampling = get_sampling(kwargs.get('sampling', None), kwargs.get('uncalibrated', False),
                                          kwargs['xp'], kwargs.get('release', DEFAULT_RELEASE))
    kwargs['sampling'] = gaiaxpy_sampling
    workers = _allowed_workers(workers, username)
    if chunksize is None:  # the default, made smaller if needed to give every worker a chunk
        chunksize = min(LOGGED_IN_CHUNKSIZE if username else ANONYMOUS_CHUNKSIZE, -(-len(xpids) // workers))
    archive = Archive(username, password, retries, RETRY_DELAY if retry_delay is None else retry_delay,
                      kwargs.get('release', DEFAULT_RELEASE))
    (res, samplings, failed), abort = _request_chunks(xpids, archive, partial(_calibrate_chunk, **kwargs), chunksize,
                                                      workers, timeout)
    if not res and abort:
        raise ArchiveUnavailable(abort)
    # e.g. chunks cancelled by an interruption
    return _assemble(res, samplings, failed, wave, xpids, NOT_ATTEMPTED if abort else DOWNLOAD_FAILED)


def _nothing_found(failed: Dict[int, str]) -> Exception:
    """The error to raise when no source has a spectrum, from the reasons"""
    reasons = list(failed.values())
    summary = ', '.join(f'{reasons.count(reason)} {reason}' for reason in sorted(set(reasons)))
    if any(reason in INCOMPLETE for reason in reasons):
        return ArchiveError(f'No XP spectra downloaded, {summary}')
    return ValueError(f'No XP spectra found, {summary}')


def _assemble(res: List[pd.DataFrame], samplings: List[np.ndarray], failed: Dict[int, str],
              wave: Optional[np.ndarray], xpids: List[int], unknown: str) -> Tuple[pd.DataFrame, np.ndarray,
                                                                                  Dict[int, str]]:
    """
    Combines calibrated pieces into (source_id/flux/flux_error, ascending wavelengths, {source ID: reason} in input
    order, unknown for sources without a result or reason), raising if there are no spectra
    """
    found = set()
    for piece in res:
        found.update(piece.source_id.astype(np.int64))
    failed = {xid: failed.get(xid, unknown) for xid in xpids if xid not in found}  # input order
    if not res:
        raise _nothing_found(failed)
    stackdf = pd.concat(res, ignore_index=True).drop_duplicates(subset='source_id')  # in case the archive repeats
    if wave is None:  # calibrate with default sampling, only known now
        wave = np.asarray(samplings[0], dtype=float)
    order = np.argsort(wave)
    if np.any(order != np.arange(len(wave))):  # make the wavelengths ascending (BP in uncalibrated mode)
        wave = wave[order]
        for col in ('flux', 'flux_error'):
            stackdf[col] = [np.asarray(arr)[order] for arr in stackdf[col]]
    return stackdf, wave, failed


def download_epochs(xpids: List[int], fnameout: str, partdir: str, chunksize: Optional[int] = None,
                    workers: int = 4, username: Optional[str] = None, password: Optional[str] = None,
                    retries: int = RETRIES, retry_delay: float = RETRY_DELAY,
                    timeout: float = TIMEOUT) -> Dict[int, str]:
    """
    Downloads the DR4 epoch XP spectra of a list of source IDs to the parquet table fnameout, one row per transit
    (see epoch_table; not written if there are no spectra). Returns {source ID: reason} for those without spectra.
    Sources already in fnameout stay there and are not downloaded again. Each finished request is kept in partdir
    until it is in fnameout, so running again resumes
    """
    xpids = list(dict.fromkeys(int(xid) for xid in xpids))
    if not xpids:
        raise ValueError('No source IDs given')
    fnameout, partdir = os.path.abspath(fnameout), os.path.abspath(partdir)  # the working directory changes
    os.makedirs(partdir, exist_ok=True)

    def save_part(idlist: List[int], spectra: Optional[Table]) -> Results:
        try:
            table = pa.table({'source_id': pa.array([], pa.int64())}) if spectra is None else epoch_table(spectra)
        except ValueError as e:
            raise ValueError(f'{e}, in the request for {", ".join(map(str, idlist))}') from e
        # the IDs asked for, so that a rerun also skips the sources without epoch spectra
        table = table.replace_schema_metadata({'sources': json.dumps(idlist)})
        part = os.path.join(partdir, f'{idlist[0]}.parquet')
        pq.write_table(table, part + '.tmp', compression='zstd')
        os.replace(part + '.tmp', part)  # only complete requests count as done
        return [], [], {}

    finished = _finished_epochs(fnameout, partdir)
    done = {xid for idlist in finished.values() for xid in idlist}
    todo = [xid for xid in xpids if xid not in done]
    if len(todo) < len(xpids):
        log.info(f'{len(xpids) - len(todo)} of {len(xpids)} sources already done')
    others = done.difference(xpids)
    if others:  # perhaps removed from the list on purpose, or perhaps their IDs were damaged by a spreadsheet
        log.warning(f'{len(others)} sources downloaded earlier (e.g. {min(others)}) are not in this list, '
                    f'keeping them in {fnameout}')
    if not todo and list(finished) == [fnameout]:  # nothing to add to the table
        found = set(pc.unique(pq.read_table(fnameout, columns=['source_id'])['source_id']).to_pylist())
        shutil.rmtree(partdir)
        return {xid: NO_XP for xid in xpids if xid not in found}
    # new parts, then a new table
    check_space((len(todo) + len(xpids) + len(others)) * EPOCH_BYTES, os.path.dirname(fnameout))
    failed, abort = {}, None
    if todo:
        workers = _allowed_workers(workers, username)
        if chunksize is None:  # the default, made smaller if needed to give every worker a chunk
            chunksize = min(EPOCH_CHUNKSIZE, -(-len(todo) // workers))
        archive = Archive(username, password, retries, retry_delay, epoch=True)
        (_, _, failed), abort = _request_chunks(todo, archive, save_part, chunksize, workers, timeout)
    finished = _finished_epochs(fnameout, partdir)
    done = {xid for idlist in finished.values() for xid in idlist}
    found = _join_epochs(finished, fnameout)
    unknown = NOT_ATTEMPTED if abort else DOWNLOAD_FAILED  # e.g. chunks cancelled by an interruption
    failed = {xid: NO_XP if xid in done else failed.get(xid, unknown) for xid in xpids if xid not in found}
    if found:
        shutil.rmtree(partdir)  # everything is in the table
    return failed


def _finished_epochs(fnameout: str, partdir: str) -> Dict[str, List[int]]:
    """The epoch table (if there is one) and the parts, with the source IDs that each was made from"""
    files = [fnameout] if os.path.exists(fnameout) else []
    files += sorted(os.path.join(partdir, name) for name in os.listdir(partdir) if name.endswith('.parquet'))
    finished = {}
    for file in files:
        sources = (pq.read_schema(file).metadata or {}).get(b'sources')
        if sources is None:
            raise ValueError(f'{file} was not written by gaiaxpy-batch --epoch: move it away and run again')
        finished[file] = json.loads(sources)
    return finished


def _join_epochs(finished: Dict[str, List[int]], fnameout: str) -> Set[int]:
    """Joins the finished files (see _finished_epochs) into fnameout, a piece at a time; returns the IDs with rows"""
    done = [xid for idlist in finished.values() for xid in idlist]
    left, found, writer = set(done), set(), None
    metadata = {'release': 'Gaia DR4', 'retrieval_type': EPOCH_RETRIEVAL_TYPE,
                'sources': json.dumps(list(dict.fromkeys(done)))}
    try:
        for file, idlist in finished.items():
            take = [xid for xid in idlist if xid in left]  # each source from one file only
            left.difference_update(take)
            with pq.ParquetFile(file) as parquet:
                for i in range(parquet.num_row_groups):
                    table = parquet.read_row_group(i)
                    table = table.filter(pc.is_in(table['source_id'], value_set=pa.array(take, pa.int64())))
                    if not len(table):
                        continue
                    if writer is None:
                        writer = pq.ParquetWriter(fnameout + '.tmp', table.schema.with_metadata(metadata),
                                                  compression='zstd')
                    if not table.schema.equals(writer.schema):
                        changed = {field.name for field in set(table.schema) ^ set(writer.schema)}
                        raise ValueError(f'The archive has changed the columns of the epoch spectra '
                                         f'({", ".join(sorted(changed)) or "their order"}): {file} does not match '
                                         f'{list(finished)[0]}, move that away and run again')
                    writer.write_table(table)
                    found.update(pc.unique(table['source_id']).to_pylist())
    finally:
        if writer is not None:
            writer.close()
    if writer is not None:
        os.replace(fnameout + '.tmp', fnameout)
    return found


def bulk_files() -> List[str]:
    """URLs of the DR4 bulk XP files (the listing service gives 1000 per page)"""
    keys = []
    while True:
        marker = f'&marker={keys[-1]}' if keys else ''
        page = urlopen(f'{BULK_LISTING}?prefix={BULK_PREFIX}{marker}').read().decode()
        keys += re.findall(r'<Key>([^<]+\.parquet)</Key>', page)
        if '<IsTruncated>true</IsTruncated>' not in page:
            break
    if not keys:
        raise ArchiveError(f'No bulk XP files listed at {BULK_LISTING}?prefix={BULK_PREFIX}')
    return [BULK_CDN + key for key in keys]


def bulk_range(url: str) -> Tuple[int, int]:
    """The smallest and largest source ID in a bulk parquet file, from its footer (two small range requests)"""
    def tail(nbytes: int) -> bytes:
        return urlopen(Request(url, headers={'Range': f'bytes=-{nbytes}'})).read()
    footer = int.from_bytes(tail(8)[:4], 'little')  # the file ends with the footer length and PAR1
    meta = pq.ParquetFile(BytesIO(b'PAR1' + tail(footer + 8))).metadata
    column = meta.schema.names.index('source_id')
    stats = [meta.row_group(i).column(column).statistics for i in range(meta.num_row_groups)]
    return min(stat.min for stat in stats), max(stat.max for stat in stats)


def bulk_rows(url: str, ids: List[int]) -> pd.DataFrame:
    """The rows of a bulk parquet file for the source IDs (the file is read into memory, not saved)"""
    return pq.read_table(BytesIO(urlopen(url).read()), filters=[('source_id', 'in', ids)]).to_pandas()


def download_bulk(xpids: List[int], partdir: str, workers: int = 4, retries: int = RETRIES,
                  retry_delay: Optional[float] = None, timeout: float = TIMEOUT,
                  **kwargs) -> Tuple[pd.DataFrame, np.ndarray, Dict[int, str]]:
    """
    As download_xp, but reads the spectra from the DR4 bulk files, workers at a time, skipping files without any of
    the sources (from their footers). The results of each file are kept in partdir, so that running again with the
    same options resumes; batch deletes partdir once everything is done
    """
    if kwargs.get('release', DEFAULT_RELEASE) != 'dr4':
        raise ValueError('--bulk is only available for Gaia DR4 (-r dr4)')
    xpids = list(dict.fromkeys(int(xid) for xid in xpids))
    if not xpids:
        raise ValueError('No source IDs given')
    kwargs['xp'] = (kwargs.get('xp') or 'RP').upper()
    wave, kwargs['sampling'] = get_sampling(kwargs.get('sampling', None), kwargs.get('uncalibrated', False),
                                            kwargs['xp'], 'dr4')
    os.makedirs(partdir, exist_ok=True)
    options = dict(sampling=None if wave is None else wave.tolist(), truncate=bool(kwargs.get('truncate')),
                   uncalibrated=bool(kwargs.get('uncalibrated')), xp=kwargs['xp'])
    optfile = os.path.join(partdir, 'options.json')
    if os.path.exists(optfile):
        with open(optfile) as f:
            if json.load(f) != options:
                raise ValueError(f'{partdir} holds spectra made with other options (-s, -t, -u or -x): '
                                 f'run with the same options to resume, or delete it to start again')
    else:
        with open(optfile, 'w') as f:
            json.dump(options, f)
    wanted = np.sort(np.array(xpids, dtype=np.int64))
    archive = Archive(retries=retries, delay=RETRY_DELAY if retry_delay is None else retry_delay)
    oldtimeout = socket.getdefaulttimeout()
    socket.setdefaulttimeout(timeout)
    try:
        urls = archive.retry(bulk_files, 'Listing the bulk files')

        def part(url: str) -> str:
            return os.path.join(partdir, os.path.basename(url))

        def work(url: str):
            name = os.path.basename(url)
            low, high = archive.retry(lambda: bulk_range(url), f'Reading the footer of {name}')
            ids = wanted[(wanted >= low) & (wanted <= high)].tolist()
            res, samplings, failed = [], [], {}
            if ids:
                coeffs = archive.retry(lambda: bulk_rows(url, ids), f'Download of {name}')
                if len(coeffs):
                    res, samplings, failed = _calibrate_rows(coeffs, **kwargs)
            if samplings and wave is None:  # GaiaXPy's default sampling, needed to resume
                tmp = os.path.join(partdir, f'{name}.sampling.npy')  # workers may write it at once: atomically
                np.save(tmp, np.asarray(samplings[0], dtype=float))
                os.replace(tmp, os.path.join(partdir, 'sampling.npy'))
            # typed even when empty: pandas 3 would otherwise make source_id float64, rounding 19 digit IDs
            reasons = pd.DataFrame({'source_id': pd.array(list(failed), dtype='int64'),
                                    'reason': pd.array(list(failed.values()), dtype='str')})
            done = pd.concat(res + [reasons], ignore_index=True)
            done.to_parquet(part(url) + '.tmp')
            os.replace(part(url) + '.tmp', part(url))  # only complete results count as done

        todo = [url for url in urls if not os.path.exists(part(url))]
        log.info(f'{len(xpids)} sources, {len(urls) - len(todo)} of {len(urls)} bulk files already done, '
                 f'using {workers} workers')
        unfinished = 0
        with redirect_stdout(StringIO()), _download_pool(workers, archive) as (pool, interrupt), \
                tqdm(total=len(todo), desc='Reading bulk files', unit='file', file=sys.stderr) as pbar:
            futures = [pool.submit(work, url) for url in todo]
            for future in _completed(futures, pool, archive, interrupt):
                try:
                    future.result()
                except ArchiveError as e:
                    unfinished += 1
                    log.error(str(e))
                pbar.update()
        if archive.interrupted:  # the finished files are kept in partdir
            raise KeyboardInterrupt
    finally:
        socket.setdefaulttimeout(oldtimeout)
    parts = [pd.read_parquet(part(url)) for url in urls if os.path.exists(part(url))]
    done = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(columns=['source_id', 'reason'])
    if len(done) and not pd.api.types.is_integer_dtype(done.source_id):
        raise ValueError(f'{partdir} holds results with float source IDs, rounded by an earlier version of '
                         f'gaiaxpy-batch: delete it and run again')
    spectra = done[done.reason.isna()] if 'reason' in done else done
    failed = {int(xid): reason for xid, reason in zip(done.source_id, done.reason) if isinstance(reason, str)}
    if wave is None and os.path.exists(os.path.join(partdir, 'sampling.npy')):
        wave = np.load(os.path.join(partdir, 'sampling.npy'))
    res = [spectra[['source_id', 'flux', 'flux_error']]] if len(spectra) else []
    return _assemble(res, [wave] if wave is not None else [], failed, wave, xpids,
                     DOWNLOAD_FAILED if unfinished else NO_XP)


def output_names(fname: str) -> Tuple[str, str, str]:
    """The full, cut (only sources with spectra) and failed csv names for an input csv"""
    stem = os.path.splitext(fname)[0] + '_XP_spectra'
    return stem + '.csv', stem + '_cut.csv', stem + '_failed.csv'


def read_ids(values: pd.Series, release: str = DEFAULT_RELEASE) -> pd.Series:
    """
    Gaia source IDs (Int64, missing where invalid) from a column read as strings (floats lose the last digits
    of 19 digit IDs), as plain integers or names such as 'Gaia DR4 123' (invalid if naming another release)
    """
    def parse(value):
        match = None if pd.isna(value) else ID_PATTERN.match(str(value))
        if not match or (match.group(1) and match.group(1).lower() != release):
            return pd.NA
        return int(match.group(2)) if int(match.group(2)) < 2 ** 63 else pd.NA
    return pd.Series([parse(value) for value in values], index=values.index, dtype='Int64')


def output_size(nsources: int, npoints: int, outputstyle: Optional[str] = None, table: Optional[str] = None) -> int:
    """Rough size [bytes] of the outputs: the full and cut csvs (or the table), and the per-object files"""
    size = nsources * npoints * 2 * (4 if table else 2 * CSV_BYTES)  # float32 flux and error, or text twice
    if outputstyle:
        size += nsources * (npoints * FILE_BYTES[outputstyle] + FILE_OVERHEAD)
    return size


def check_space(size: int, directory: str):
    """Logs the size [bytes] the outputs will take, and raises an OSError if directory's disk lacks the space"""
    free = shutil.disk_usage(directory).free
    log.info(f'The outputs will take up to about {size / 1e9:.1f} GB ({free / 1e9:.0f} GB free)')
    if size > free:
        raise OSError(f'The outputs need about {size / 1e9:.1f} GB but only {free / 1e9:.1f} GB is free: '
                      f'free some space, use fewer wavelengths (-s) or leave out the per-object files (-o)')


def read_input(fname: str, idcolname: str = 'source_id', header_only: bool = False) -> pd.DataFrame:
    """The input csv (source IDs as strings: floats would lose digits of 19 digit IDs) or VOTable"""
    if fname.lower().endswith(VOTABLE_EXTENSIONS):
        df = Table.read(fname, format='votable').to_pandas()
        if idcolname in df:
            df[idcolname] = df[idcolname].astype('string')
        return df
    return pd.read_csv(fname, dtype={idcolname: str}, nrows=0 if header_only else None)


def validate_inputs(fname: str, idcolname: str = 'source_id', namecol: Optional[str] = None,
                    outputstyle: Optional[str] = None, sampling: Optional[np.ndarray] = None,
                    uncalibrated: bool = False, xp: Optional[str] = None, release: str = DEFAULT_RELEASE):
    """Checks the input file and options before anything is downloaded, raising a ValueError or OSError if wrong"""
    if not os.path.isfile(fname):
        raise FileNotFoundError(f'Input file {fname} not found')
    if not fname.lower().endswith(('.csv',) + VOTABLE_EXTENSIONS):
        raise ValueError(f'Input file {fname} must be a csv (comma separated values) file ending .csv, '
                         f'or a VOTable ending {" or ".join(VOTABLE_EXTENSIONS)}')
    columns = list(read_input(fname, idcolname, header_only=True).columns)
    for column, flag in ((idcolname, '-i'), (namecol, '-n')):
        if column is not None and column not in columns:
            raise ValueError(f'Column {column!r} not found in {fname}, which has the columns {columns}; '
                             f'choose the column with {flag}')
    if outputstyle not in (None, 'fits', 'txt'):
        raise ValueError(f'The output style must be fits or txt, not {outputstyle!r}')
    if xp is not None and not uncalibrated:
        log.warning(f'-x {xp} only applies to uncalibrated (-u) spectra, calibrated spectra combine BP and RP')
    get_sampling(sampling, uncalibrated, xp, release)
    outdir = os.path.dirname(os.path.abspath(fname))
    if not os.access(outdir, os.W_OK):
        raise PermissionError(f'Cannot write the outputs to {outdir}, copy the input csv somewhere writable')


def object_names(ids: pd.Series, names: Optional[pd.Series] = None, release: str = DEFAULT_RELEASE) -> List[str]:
    """
    File names (without extension) for the per-object spectra: the object name made safe for a file name,
    or Gaia<RELEASE>_<source_id> without one (or names None). Names shared by different sources get _<source_id> added
    """
    files = []
    for i, xid in enumerate(ids):
        name = None if names is None else names.iloc[i]
        name = '' if name is None or pd.isna(name) else UNSAFE_PATTERN.sub('_', str(name).strip()).strip('._')
        files.append(name or f'Gaia{release.upper()}_{int(xid)}')
    counts = Counter(files)
    duplicates = sorted(name for name, count in counts.items() if count > 1)
    if duplicates:
        log.warning(f'{len(duplicates)} names are shared by several sources (e.g. {duplicates[0]}), '
                    f'their files are named <name>_<source_id>')
    return [f'{name}_{int(xid)}' if counts[name] > 1 else name for name, xid in zip(files, ids)]


def save_table(df: pd.DataFrame, fname: str, wave: np.ndarray, fmt: str, release: str = DEFAULT_RELEASE,
               uncalibrated: bool = False, xp: str = 'RP'):
    """
    Saves the sources with spectra (df: the input columns, flux and flux_error) as one parquet or fits table:
    flux and flux_error as float32 array columns (about 7 significant digits, far below the spectra's own
    uncertainties), the wavelengths [nm] once (parquet metadata 'wavelength', or the fits WAVELENGTH extension)
    """
    if fmt not in ('parquet', 'fits'):
        raise ValueError(f'The table format must be parquet or fits, not {fmt!r}')
    columns = df.drop(columns=['flux', 'flux_error'])
    flux, error = (np.vstack(df[col].to_numpy()).astype(np.float32) for col in ('flux', 'flux_error'))
    unit = 'electron/s' if uncalibrated else 'W m-2 nm-1'
    meta = {'release': f'Gaia {release.upper()}', 'gaiaxpy': gaiaxpy.__version__, 'flux_unit': unit,
            'xpmode': f'convert {xp}' if uncalibrated else 'calibrate'}
    if fmt == 'parquet':
        table = pa.Table.from_pandas(columns, preserve_index=False)
        for name, values in (('flux', flux), ('flux_error', error)):
            table = table.append_column(name, pa.FixedSizeListArray.from_arrays(values.ravel(), values.shape[1]))
        table = table.replace_schema_metadata({**(table.schema.metadata or {}),
                                               b'wavelength': json.dumps(wave.tolist()).encode(),
                                               **{key.encode(): value.encode() for key, value in meta.items()}})
        pq.write_table(table, fname, compression='zstd')
        return
    t = Table.from_pandas(columns)
    t['flux'], t['flux_error'] = flux, error
    if not uncalibrated:  # electron is not a FITS standard unit, so it goes in the header below instead
        t['flux'].unit = t['flux_error'].unit = unit
    spectra = fits.table_to_hdu(t)
    spectra.name = 'SPECTRA'
    for key, value in meta.items():
        spectra.header[TABLE_KEYS[key]] = value
    if uncalibrated:
        for i, col in enumerate(spectra.columns, 1):
            if col.name in ('flux', 'flux_error'):
                spectra.header[f'TUNIT{i}'] = unit
    wavelength = fits.ImageHDU(np.asarray(wave, dtype=float), name='WAVELENGTH')
    wavelength.header['BUNIT'] = 'nm'
    fits.HDUList([fits.PrimaryHDU(), spectra, wavelength]).writeto(fname, overwrite=True)


def read_table(fname: str) -> Tuple[pd.DataFrame, np.ndarray, Dict[str, str]]:
    """
    Reads a table written by save_table: (the input columns with flux and flux_error arrays, the wavelengths [nm],
    its metadata: release, gaiaxpy, flux_unit, xpmode)
    """
    if fname.lower().endswith('.parquet'):
        meta = {key.decode(): value.decode() for key, value in pq.read_schema(fname).metadata.items()}
        if 'wavelength' not in meta:
            raise ValueError(f'{fname} is not a table written by gaiaxpy-batch --table (no wavelength metadata)')
        return pd.read_parquet(fname), np.array(json.loads(meta.pop('wavelength'))), meta
    if not fname.lower().endswith('.fits'):
        raise ValueError(f'{fname} must be a parquet or fits table written by gaiaxpy-batch --table')
    with fits.open(fname) as hdus:
        if 'SPECTRA' not in hdus or 'WAVELENGTH' not in hdus:
            raise ValueError(f'{fname} is not a table written by gaiaxpy-batch --table '
                             f'(no SPECTRA and WAVELENGTH extensions)')
        data, header = hdus['SPECTRA'].data, hdus['SPECTRA'].header
        wave = np.array(hdus['WAVELENGTH'].data, dtype=float)
        df = Table(data)[[name for name in data.names if name not in ('flux', 'flux_error')]].to_pandas()
        df['flux'], df['flux_error'] = list(np.array(data['flux'])), list(np.array(data['flux_error']))
    meta = {key: str(header[fitskey]) for key, fitskey in TABLE_KEYS.items()}
    return df, wave, meta


def unpack(fname: str, outputstyle: str = 'fits', idcolname: str = 'source_id', namecol: Optional[str] = None):
    """Saves one fits or txt file per source of a gaiaxpy-batch --table file, in outputspectra/ next to it"""
    fname = os.path.abspath(fname)
    if not os.path.isfile(fname):
        raise FileNotFoundError(f'Table {fname} not found')
    df, wave, meta = read_table(fname)
    for column, flag in ((idcolname, '-i'), (namecol, '-n')):
        if column is not None and column not in df:
            raise ValueError(f'Column {column!r} not found in {fname}, which has the columns {list(df.columns)}; '
                             f'choose the column with {flag}')
    fpath = os.path.join(os.path.dirname(fname), 'outputspectra')
    check_space(len(df) * (len(wave) * FILE_BYTES[outputstyle] + FILE_OVERHEAD), os.path.dirname(fname))
    xpmode = meta['xpmode'].split()
    save_objects(df, wave, fpath, outputstyle, idcolname, namecol, meta['release'].split()[-1].lower(),
                 xpmode[0] == 'convert', xpmode[-1])
    log.info(f'Saved {len(df)} spectra to {fpath}')


def unpack_main(argv: Optional[List[str]] = None):
    """Command line entry point of gaiaxpy-unpack. Exits with status 2 if the inputs are wrong"""
    parser = argparse.ArgumentParser(description='Saves one fits or txt file per source (in outputspectra/ next to '
                                                 'the table) from a table written by gaiaxpy-batch --table')
    parser.add_argument('-f', '--filename', required=True, help='The parquet or fits table')
    parser.add_argument('-o', '--outputstyle', choices=('fits', 'txt'), default='fits',
                        help='Format of the per-object files (default: fits)')
    parser.add_argument('-i', '--idcolname', default='source_id', help='Name of the source ID column')
    parser.add_argument('-n', '--namecol', help='Column of object names for the file names '
                                                '(default: Gaia<release>_<source_id>)')
    args = parser.parse_args(argv)
    handler = logging.StreamHandler(sys.stderr)
    handler.setFormatter(ConsoleFormatter())
    log.handlers, log.propagate = [handler], False
    log.setLevel('INFO')
    try:
        unpack(args.filename, args.outputstyle, args.idcolname, args.namecol)
    except (OSError, ValueError) as e:
        log.error(str(e))
        sys.exit(2)


def save_failed(failed: Dict[Union[int, str], str], fnamefail: str):
    """Saves {source ID: reason} to the failed csv, or removes an earlier one if nothing failed"""
    if failed:
        pd.DataFrame({'source_id': list(failed.keys()), 'reason': list(failed.values())}).to_csv(fnamefail,
                                                                                               index=False)
    elif os.path.exists(fnamefail):
        os.remove(fnamefail)


def save(df: pd.DataFrame, fname: str, wave: np.ndarray, failed: Optional[Dict[Union[int, str], str]] = None,
         **kwargs):
    """
    Saves the input csv merged with the spectra (df) to the full and cut csvs (or with kwargs table, the sources
    with spectra to one parquet or fits table), failed ({source ID: reason}) to the failed csv, and with kwargs
    outputstyle fits or txt, one file per object (kwargs idcolname, namecol, release, uncalibrated and xp as for
    batch)
    """
    outputstyle = kwargs.get('outputstyle', None)
    idcolname = kwargs.get('idcolname', 'source_id')
    namecol = kwargs.get('namecol', None)
    uncalibrated = kwargs.get('uncalibrated', False)
    fnameout, fnamecut, fnamefail = output_names(fname)
    fpath = os.path.join(os.path.dirname(os.path.abspath(fname)), 'outputspectra')

    dfcut = df.dropna(subset=['flux', ])
    table = kwargs.get('table', None)
    if table:
        save_table(dfcut, os.path.splitext(fnameout)[0] + '.' + table, wave, table,
                   kwargs.get('release', DEFAULT_RELEASE), uncalibrated, kwargs.get('xp', 'RP'))
    else:
        with np.printoptions(threshold=sys.maxsize, linewidth=sys.maxsize):  # full arrays, not numpy's summary
            df.to_csv(fnameout, index=False)
            dfcut.to_csv(fnamecut, index=False)
    save_failed(failed or {}, fnamefail)

    if outputstyle is not None:
        save_objects(dfcut, wave, fpath, outputstyle, idcolname, namecol, kwargs.get('release', DEFAULT_RELEASE),
                     uncalibrated, kwargs.get('xp', 'RP'))


def save_objects(df: pd.DataFrame, wave: np.ndarray, fpath: str, outputstyle: str = 'fits',
                 idcolname: str = 'source_id', namecol: Optional[str] = None, release: str = DEFAULT_RELEASE,
                 uncalibrated: bool = False, xp: str = 'RP'):
    """
    Saves one fits or txt file per source of df (with flux and flux_error) in fpath, named from namecol or
    Gaia<RELEASE>_<source_id>; a source listed twice is saved once
    """
    if outputstyle not in ('fits', 'txt'):
        raise ValueError(f'The output style must be fits or txt, not {outputstyle!r}')
    fluxunit = 'electron/s' if uncalibrated else 'W m-2 nm-1'
    objects = df.drop_duplicates(subset=idcolname)
    names = object_names(objects[idcolname], objects[namecol] if namecol and namecol != idcolname else None, release)
    os.makedirs(fpath, exist_ok=True)
    for (_, row), objname in tqdm(zip(objects.iterrows(), names), total=len(objects), desc='Saving spectra to files',
                                  file=sys.stderr):
        objpath = os.path.join(fpath, objname)
        arr = np.array((wave, row.flux, row.flux_error)).T
        if outputstyle == 'txt':
            np.savetxt(objpath + '.txt', arr, header=f'wave[nm] flux[{fluxunit}] fluxerror[{fluxunit}]')
        else:
            t = Table(arr, names=('wave', 'flux', 'fluxerror'),
                      units=('nm', None, None) if uncalibrated else ('nm', fluxunit, fluxunit))
            t.meta['SOURCEID'] = int(row[idcolname])
            name = row[namecol] if namecol else None
            t.meta['OBJECT'] = str(name).strip() if name is not None and pd.notna(name) and str(name).strip() \
                else objname  # blank names (as fits tables store missing ones) are missing
            t.meta['XPMODE'] = f'convert {xp}' if uncalibrated else 'calibrate'
            t.meta['RELEASE'] = f'Gaia {release.upper()}'
            t.meta['GAIAXPY'] = gaiaxpy.__version__
            hdu = fits.table_to_hdu(t)
            if uncalibrated:  # electron is not a FITS standard unit, which astropy would silently drop
                hdu.header['TUNIT2'] = hdu.header['TUNIT3'] = fluxunit
            hdu.writeto(objpath + '.fits', overwrite=True)


def read_sources(fname: str, idcolname: str, release: str) -> Tuple[pd.DataFrame, Dict[str, str]]:
    """The input table with its source IDs as Int64 (missing where invalid), and {invalid ID: reason}"""
    df = read_input(fname, idcolname)
    ids = read_ids(df[idcolname], release)
    invalid = {'' if pd.isna(value) else str(value): INVALID_ID for value in df[idcolname][ids.isna()]}
    if invalid:
        examples = ', '.join(repr(value) for value in list(invalid)[:3])
        hint = (' (written in scientific notation, e.g. by a spreadsheet, so digits have been lost)'
                if any('e+' in value.lower() for value in invalid) else
                ' (named for another release: choose the release with -r)'
                if any((m := ID_PATTERN.match(value)) and m.group(1) for value in invalid) else '')
        nrows = int(ids.isna().sum())
        log.warning(f'{nrows} row{"s have" if nrows > 1 else " has"} no valid Gaia {release.upper()} source ID{hint}, '
                    f'e.g. {examples}')
    df[idcolname] = ids
    if ids.isna().all():
        raise ValueError(f'No valid Gaia {release.upper()} source IDs in column {idcolname!r} of {fname}')
    return df, invalid


def _summary(reasons: List[str]) -> str:
    """The number of sources failing for each reason, for log messages"""
    return ''.join(f', {reasons.count(reason)} {reason}' for reason in sorted(set(reasons)))


def batch(fname: str, **kwargs) -> pd.DataFrame:
    """
    Downloads, calibrates and saves the XP spectra of the source IDs in a csv; kwargs are the long command line
    options (sampling as an array). Returns the csv (source ID column as integers) with flux and flux_error added;
    its attrs['incomplete'] is the number of sources that could not be downloaded (worth trying again later)
    """
    if kwargs.pop('epoch', False):
        raise ValueError('batch saves the mean spectra, use batch_epochs for the epoch spectra')
    fname = os.path.abspath(fname)
    idcolname = kwargs.get('idcolname', 'source_id')
    release = kwargs.setdefault('release', DEFAULT_RELEASE)
    validate_inputs(fname, idcolname, kwargs.get('namecol', None), kwargs.get('outputstyle', None),
                    kwargs.get('sampling', None), kwargs.get('uncalibrated', False), kwargs.get('xp', None),
                    release)
    kwargs['xp'] = (kwargs.get('xp') or 'RP').upper()
    bulk = kwargs.pop('bulk', False)
    if bulk and release != 'dr4':
        raise ValueError('--bulk is only available for Gaia DR4 (-r dr4)')
    kwargs['username'], kwargs['password'] = get_credentials(kwargs.get('username', None),
                                                             kwargs.get('password', None),
                                                             kwargs.pop('anonymous', False) or bulk)
    df, invalid = read_sources(fname, idcolname, release)
    ids = df[idcolname]
    wave, _ = get_sampling(kwargs.get('sampling', None), kwargs.get('uncalibrated', False), kwargs['xp'], release)
    size = output_size(int(ids.notna().sum()), DEFAULT_POINTS[release] if wave is None else len(wave),
                       kwargs.get('outputstyle', None), kwargs.get('table', None))
    check_space(size, os.path.dirname(fname))
    partdir = os.path.splitext(fname)[0] + '_XP_bulk'
    if bulk:
        stackdf, wave, failed = download_bulk(ids.dropna().tolist(), partdir, **kwargs)
    else:
        stackdf, wave, failed = download_xp(ids.dropna().tolist(), **kwargs)
    stackdf = stackdf.astype({'source_id': 'Int64'}).rename(columns={'source_id': idcolname})
    combdf = pd.merge(df, stackdf, on=idcolname, how='left')
    failed = {**failed, **invalid}
    reasons = list(failed.values())
    log.info(f'{len(stackdf)} of {len(stackdf) + len(failed)} sources have XP spectra{_summary(reasons)}')
    npartial = int(sum(np.isnan(np.asarray(flux, dtype=float)).any() for flux in stackdf.flux))
    if npartial:  # e.g. calibrated spectra of sources with only an RP spectrum are NaN below about 640 nm
        log.warning(f'{npartial} of the spectra are partial, NaN where a band is missing (e.g. below about 640 nm '
                    f'for sources with only an RP spectrum, as for many very red sources): check for NaNs before '
                    f'integrating or fitting them')
    save(combdf, fname, wave, failed, **kwargs)
    combdf.attrs['incomplete'] = sum(reason in INCOMPLETE for reason in reasons)
    if combdf.attrs['incomplete']:
        log.error(f'{combdf.attrs["incomplete"]} sources could not be downloaded, try them again later with '
                  + ('the same command (it resumes)' if bulk else
                     f'-f {output_names(fname)[2]} (the reason column says which)'))
    elif bulk:
        shutil.rmtree(partdir)  # everything is saved, the per-file results are no longer needed
    return combdf


def batch_epochs(fname: str, idcolname: str = 'source_id', anonymous: bool = False, username: Optional[str] = None,
                 password: Optional[str] = None, **kwargs) -> Tuple[str, Dict[Union[int, str], str]]:
    """
    Downloads the DR4 epoch XP spectra of the source IDs in a csv to <input>_XP_epochs.parquet, one row per transit
    (kwargs: chunksize, workers, retries, retry_delay and timeout, as for download_epochs). Returns the name of the
    table and {source ID: reason} for the sources without spectra, which are also saved to a csv
    """
    fname = os.path.abspath(fname)
    validate_inputs(fname, idcolname)
    username, password = get_credentials(username, password, anonymous)
    df, invalid = read_sources(fname, idcolname, 'dr4')
    ids = df[idcolname].dropna().unique().tolist()
    stem = os.path.splitext(fname)[0] + '_XP_epochs'
    fnameout, fnamefail, partdir = stem + '.parquet', stem + '_failed.csv', stem + '_parts'
    # several failures in a row stop the downloads, so sources that failed before go last, the latest at the very end
    before = {}
    if os.path.exists(fnamefail):
        table = pd.read_csv(fnamefail, dtype=str)
        before = {xid: i for i, xid in enumerate(read_ids(table.source_id[table.reason == DOWNLOAD_FAILED]).dropna())}
        ids.sort(key=lambda xid: before.get(xid, -1))
    failed = download_epochs(ids, fnameout, partdir, username=username, password=password, **kwargs)
    latest = {xid for xid, reason in failed.items() if reason == DOWNLOAD_FAILED}
    failed = {xid: DOWNLOAD_FAILED if reason == NOT_ATTEMPTED and xid in before else reason  # still to be last
              for xid, reason in sorted(failed.items(), key=lambda item: item[0] in latest)}
    failed.update(invalid)
    save_failed(failed, fnamefail)
    if not os.path.exists(fnameout):
        raise _nothing_found(failed)
    reasons = list(failed.values())
    log.info(f'{len(ids) + len(invalid) - len(failed)} of {len(ids) + len(invalid)} sources have epoch XP spectra'
             f'{_summary(reasons)}: {pq.read_metadata(fnameout).num_rows} transits saved to {fnameout}')
    incomplete = sum(reason in INCOMPLETE for reason in reasons)
    if incomplete:
        log.error(f'{incomplete} sources could not be downloaded, try them again later with the same command '
                  f'(it resumes)')
    return fnameout, failed


class ConsoleFormatter(logging.Formatter):
    """Log messages as 'LEVEL: message', but plain 'message' for information"""

    def format(self, record: logging.LogRecord) -> str:
        message = record.getMessage()
        return message if record.levelno == logging.INFO else f'{record.levelname}: {message}'


def main(argv: Optional[List[str]] = None):
    """
    Command line entry point. Exits with status 0 if everything was downloaded (or has no XP spectrum), 1 if some
    sources could not be downloaded, and 2 if nothing could be downloaded or the inputs are wrong
    """
    argv = sys.argv[1:] if argv is None else argv
    if argv == ['mcp']:
        from gaiaxpy_batch_mcp import main as mcp_main  # it imports this module
        return mcp_main()
    kwargs = vars(sysargs(argv))
    fname, verbose = kwargs.pop('filename'), kwargs.pop('verbose')
    handler = logging.StreamHandler(sys.stderr)
    handler.setFormatter(ConsoleFormatter())
    log.handlers = [handler]
    log.setLevel('DEBUG' if verbose else 'INFO')
    log.propagate = False
    astroquery_log.setLevel('INFO' if verbose else 'ERROR')
    astroquery_log.propagate = False  # astroquery has its own handler, don't print its messages twice
    try:
        if kwargs.pop('epoch'):
            options = {key: value for key, value in kwargs.items() if key not in MEAN_ONLY_OPTIONS + ('release',)}
            incomplete = any(reason in INCOMPLETE for reason in batch_epochs(fname, **options)[1].values())
        else:
            incomplete = batch(fname, **kwargs).attrs.get('incomplete')
    except (ArchiveError, OSError, ValueError) as e:
        log.error(str(e) if isinstance(e, ArchiveError) and 'downloaded' in str(e) else f'Nothing downloaded: {e}')
        sys.exit(2)
    if incomplete:
        sys.exit(1)


if __name__ == '__main__':
    main()
