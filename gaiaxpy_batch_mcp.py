# coding: utf-8
"""
MCP server of gaiaxpy-batch: lets AI assistants find Gaia sources and download their BP/RP (XP) spectra.

Runs on the user's computer over stdio (gaiaxpy-batch mcp) and saves the spectra there. Downloads take minutes to
hours, longer than a tool call may last, so each one is a gaiaxpy-batch process of its own (run_job), which carries on
if the assistant is closed. It is described by <name>_download.json, next to its log and outputs.
"""
from concurrent.futures import ThreadPoolExecutor
import csv
from io import StringIO
import json
import math
import os
import re
import signal
import subprocess
import sys
import threading
import time
from typing import Annotated, Any, Dict, List, Literal, Optional, Tuple
from urllib.parse import urlencode
from urllib.request import Request, urlopen

from mcp.server import MCPServer
from mcp.server.mcpserver.exceptions import ToolError
from mcp.types import ToolAnnotations
from pydantic import Field

import gaiaxpy_batch as gb

DEFAULT_DIR = os.path.join('~', 'gaia_spectra')
SIMBAD_SERVERS = ('simbad.cds.unistra.fr', 'simbad.idia.ac.za', 'simbad.harvard.edu')  # and its mirrors
SIMBAD_TIMEOUT = 15.  # seconds
HEARTBEAT = 5.  # seconds between the signs of life of a download (the modification time of its json)
DEAD_AFTER = 60.  # seconds without one before a download is taken to have been killed
WAIT = 20.  # seconds that a call waits for a download to finish: few enough for the time limits of clients
LOG_LINES = 15
QUERY_POLL = 2.  # seconds
ANONYMOUS_ROWS = 50000  # the archive cuts longer query results without saying so, unless logged in
JOB_ENDS = ('COMPLETED', 'ERROR', 'ABORTED')  # phases of an archive job
FORMATS = {'parquet': ['--table', 'parquet'], 'fits': ['--table', 'fits'], 'csv': [],
           'fits_per_source': ['-o', 'fits'], 'txt_per_source': ['-o', 'txt']}
STOPPED = 130  # as the exit status of Ctrl-C
STATES = {0: 'finished', 1: 'incomplete', 2: 'failed', STOPPED: 'stopped'}  # by exit status of gaiaxpy-batch
ANSI_PATTERN = re.compile(r'\x1b\[\w')  # tqdm moving the cursor
PROGRESS_PATTERN = re.compile(r'[^|]*\|[^|]*\| *(\d+)/(\d+) \[[^\]]*\]')  # a tqdm bar; messages can follow it
NAME_PATTERN = re.compile(r'[\w.+-]+')

START_LOCK = threading.Lock()  # tools run in threads: one download at a time is checked and started

SourceID = Annotated[str, Field(pattern=r'^\d{1,19}$')]  # text: many clients round 19 digit numbers
Release = Annotated[Literal['dr4', 'dr3'], Field(description='Gaia data release; source IDs differ between them')]
Folder = Annotated[str, Field(description='Folder for the files, created if needed')]
Name = Annotated[str, Field(description='Name of this list of sources, used for the file names, e.g. white_dwarfs')]

server = MCPServer(
    'gaiaxpy-batch', title='Gaia spectra', version=gb.__version__,
    website_url='https://github.com/Will-Cooper/gaiaxpy-batch',
    instructions='Finds Gaia sources and downloads their BP/RP (XP) low resolution spectra from the ESA Gaia archive, '
                 'for one source or millions, calibrated with GaiaXPy. It handles the request limits, retries and '
                 'resuming, so there is no need to write astroquery or GaiaXPy code for downloading. Typical use: '
                 'find_gaia_sources for named objects, or query_gaia_archive for a selection, then '
                 'download_gaia_spectra, then check_gaia_download until it has finished. A source ID of one data '
                 'release is not always valid in another: convert with find_gaia_sources.')


def _folder(output_dir: str) -> str:
    folder = os.path.abspath(os.path.expanduser(output_dir))
    os.makedirs(folder, exist_ok=True)
    return folder


def _stem(output_dir: str, name: str) -> str:
    """The path of the files called name, without extension"""
    if not NAME_PATTERN.fullmatch(name):
        raise ToolError(f'The name {name!r} can only have letters, digits and . _ + -')
    return os.path.join(_folder(output_dir), name)


def _credentials() -> Tuple[Optional[str], Optional[str]]:
    """Username and password for the archive, both None (anonymous) unless both are set"""
    username, password = os.environ.get('GAIA_USERNAME'), os.environ.get('GAIA_PASSWORD')
    return (username, password) if username and password else (None, None)


def _simbad(name: str) -> List[Dict[str, str]]:
    """The object with this name in SIMBAD, one row per Gaia ID it has (gaia_id empty if none); no rows if unknown"""
    quoted = name.replace("'", "''")
    query = ("SELECT o.main_id, o.ra, o.dec, i2.id AS gaia_id FROM ident AS i1 JOIN basic AS o ON o.oid = i1.oidref "
             "LEFT JOIN ident AS i2 ON i2.oidref = i1.oidref AND i2.id LIKE 'Gaia DR%' "
             f"WHERE i1.id = '{quoted}'")
    data = urlencode({'REQUEST': 'doQuery', 'LANG': 'ADQL', 'FORMAT': 'csv', 'QUERY': query}).encode()
    errors = []
    for host in SIMBAD_SERVERS:
        try:
            with urlopen(Request(f'https://{host}/simbad/sim-tap/sync', data=data), timeout=SIMBAD_TIMEOUT) as response:
                text = response.read().decode()
        except OSError as e:
            errors.append(f'{host}: {e}')
            continue
        rows = csv.DictReader(StringIO(text))
        if 'gaia_id' in (rows.fieldnames or []):
            return list(rows)
        errors.append(f'{host}: not an answer to the query (perhaps a maintenance page)')
    raise ToolError(f'SIMBAD is not answering ({"; ".join(errors)}). Try again later, or find the source by its '
                    f'position with query_gaia_archive')


def _archive_query(adql: str):
    """The result of an ADQL query as an astropy table, run as a queued job: the archive refuses others when busy"""
    archive = gb.Archive(*_credentials(), retries=2, delay=5.)
    try:
        job = archive.retry(lambda: archive.session().launch_job_async(adql, background=True), 'Sending the query')
        while (phase := archive.retry(lambda: job.get_phase(update=True), 'Checking the query')) not in JOB_ENDS:
            time.sleep(QUERY_POLL)
        if phase == 'COMPLETED':
            return archive.retry(job.get_results, 'Download of the query result')
        reason = str(job.get_error())
    except Exception as e:
        raise ToolError(f'The Gaia archive could not run the query: {gb._short(e)}') from e
    raise ToolError(f'The Gaia archive refused the query: {reason}')  # e.g. an unknown column, for the assistant to fix


@server.tool(annotations=ToolAnnotations(title='Find Gaia sources by name', read_only_hint=True, open_world_hint=True))
def find_gaia_sources(
        names: Annotated[List[str], Field(min_length=1, max_length=100, description=(
            "Object names, e.g. Barnard's star or TRAPPIST-1, or Gaia DR3 IDs to convert, as Gaia DR3 123"))],
        release: Release = 'dr4') -> List[Dict[str, Any]]:
    """
    Gaia source IDs of stars and other objects by name (from SIMBAD), or the Gaia DR4 IDs of Gaia DR3 IDs.
    Safer than searching by position, which misses stars that have moved. Some sources have another ID in DR4 than in
    DR3, so IDs from papers and catalogues made with DR3 need converting before using them with DR4.
    """
    def lookup(name: str) -> Dict[str, Any]:
        match = gb.ID_PATTERN.match(name)
        if match and (match.group(1) or '').upper() == 'DR3':
            return {'name': name, 'dr3': match.group(2)}
        if match:
            return {'name': name, 'note': 'Write DR3 source IDs as Gaia DR3 <number>'}
        rows = _simbad(name)
        if not rows:
            return {'name': name, 'note': 'Not found in SIMBAD: check the spelling, or search by position'}
        found = {'name': name, 'simbad_name': rows[0]['main_id'], 'ra': rows[0]['ra'], 'dec': rows[0]['dec']}
        for row in rows:
            match = gb.ID_PATTERN.match(row['gaia_id'] or '')
            if match and match.group(1).lower() in gb.RETRIEVAL_TYPES:
                found[match.group(1).lower()] = match.group(2)
        return found

    with ThreadPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(lookup, names))
    convert = sorted({row['dr3'] for row in results if 'dr3' in row and 'dr4' not in row})
    matches: Dict[str, List[Any]] = {}
    if release == 'dr4' and convert:
        for row in _archive_query('SELECT dr3_source_id, source_id, angular_distance FROM gaiadr4.dr3_neighbourhood '
                                  f"WHERE probable_match = 'true' AND dr3_source_id IN ({', '.join(convert)}) "
                                  'ORDER BY angular_distance'):
            matches.setdefault(str(row['dr3_source_id']), []).append(str(row['source_id']))
    for row in results:
        dr3, dr4 = row.pop('dr3', None), row.pop('dr4', None)
        if release == 'dr4' and not dr4 and dr3:
            candidates = matches.get(dr3, [])
            dr4 = candidates[0] if candidates else None
            if dr4 != dr3:
                row['note'] = f'The DR3 ID was {dr3}' if dr4 else f'No match in DR4 for the DR3 ID {dr3}'
            if len(candidates) > 1:
                row['other_matches'] = candidates[1:]
        row['source_id'] = dr4 if release == 'dr4' else dr3
        if row['source_id'] is None:
            row.setdefault('note', f'SIMBAD has no Gaia {release.upper()} ID for it: search by position')
    return results


@server.tool(annotations=ToolAnnotations(title='Query the Gaia archive', read_only_hint=False, destructive_hint=False,
                                         open_world_hint=True))
def query_gaia_archive(
        adql: Annotated[str, Field(description='An ADQL query. Start it with SELECT TOP n while trying it out')],
        name: Name, output_dir: Folder = DEFAULT_DIR) -> Dict[str, Any]:
    """
    Runs an ADQL query on the ESA Gaia archive and saves the result as <name>.csv, whose source_id column
    download_gaia_spectra can use. For selecting sources by position, magnitude, colour, parallax and so on, from
    gaiadr4.gaia_source (or gaiadr3.gaia_source). In DR4, joining gaiadr4.xp_summary USING (source_id) keeps the
    sources that have mean XP spectra. Returns the number of rows and the first few.
    """
    path = _stem(output_dir, name) + '.csv'
    if os.path.exists(path):
        raise ToolError(f'{path} already exists: choose another name')
    df = _archive_query(adql).to_pandas()
    df.to_csv(path, index=False)
    result = {'file': path, 'rows': len(df), 'first_rows': df.head(5).astype(str).to_dict('records')}
    if len(df) == ANONYMOUS_ROWS and _credentials()[0] is None:
        result['warning'] = (f'Probably incomplete: without logging in, the archive returns only the first '
                             f'{ANONYMOUS_ROWS} rows. Split the query (e.g. by ranges of random_index), or have the '
                             f'user set GAIA_USERNAME and GAIA_PASSWORD for this server')
    return result


@server.tool(annotations=ToolAnnotations(title='Download Gaia spectra', read_only_hint=False, destructive_hint=True,
                                         open_world_hint=True))
def download_gaia_spectra(
        source_ids: Annotated[Optional[List[SourceID]], Field(
            description='Source IDs of this data release, as text. Or give input_file')] = None,
        input_file: Annotated[Optional[str], Field(
            description='A csv or VOTable of sources instead; the spectra are saved next to it')] = None,
        name: Name = 'gaia_sources', output_dir: Folder = DEFAULT_DIR,
        id_column: Annotated[str, Field(description='The column of source IDs in input_file')] = 'source_id',
        kind: Annotated[Literal['mean', 'epoch'], Field(description=(
            'mean: one calibrated spectrum per source (W m-2 nm-1 against nm). epoch: DR4 only, the uncalibrated BP '
            'and RP spectra of every transit, for variability; about 8 sources a minute'))] = 'mean',
        release: Release = 'dr4',
        wavelength_range: Annotated[Optional[List[float]], Field(min_length=3, max_length=3, description=(
            'Mean spectra only: first and last wavelength and step in nm, within 330 to 1050, e.g. [400, 1000, 2] '
            '(ends at the last whole step). '
            "GaiaXPy's default if not given"))] = None,
        file_format: Annotated[Literal['parquet', 'fits', 'csv', 'fits_per_source', 'txt_per_source'], Field(
            description='Mean spectra only: one table, or also one file per source')] = 'parquet',
        bulk: Annotated[bool, Field(description=(
            'DR4 mean spectra of hundreds of thousands of sources or more: streams the 21 TB of bulk files for a day '
            'or more, instead of asking the archive'))] = False) -> Dict[str, Any]:
    """
    Downloads Gaia BP/RP (XP) spectra of any number of sources from the ESA Gaia archive, calibrated with GaiaXPy,
    and saves them on this computer. Splits long lists into requests, retries failures, and runs in the background:
    if it is still running when this returns, follow it with check_gaia_download. Calling it again with the same
    arguments resumes epoch and bulk downloads; other downloads of the same name replace the earlier spectra.
    """
    if (source_ids is None) == (input_file is None):
        raise ToolError('Give either source_ids or input_file')
    if kind == 'epoch' and (wavelength_range or bulk or file_format != 'parquet' or release != 'dr4'):
        raise ToolError('Epoch spectra are only in DR4, and are saved as the archive has them in one parquet table: '
                        'leave out wavelength_range, bulk, file_format and release')
    sampling = None
    if wavelength_range:
        start, end, step = wavelength_range
        if not (start < end and 0 < step <= end - start):
            raise ToolError('wavelength_range must be [first, last, step] with first < last and a positive step')
        steps = math.floor((end - start) / step + 1e-9)
        sampling = ['linspace', str(start), str(start + steps * step), str(steps + 1)]
    if input_file is None:
        stem, id_column = _stem(output_dir, name), 'source_id'
        path = stem + '.csv'
    else:
        path = os.path.abspath(os.path.expanduser(input_file))
        stem = os.path.splitext(path)[0]
    args = ['-f', path, '-i', id_column, '-r', release]
    if _credentials()[0] is None:
        args.append('--anonymous')
    args += ['--epoch'] if kind == 'epoch' else FORMATS[file_format] + ['--bulk'] * bulk
    if sampling:
        args += ['-s', *sampling]
    with START_LOCK:
        if _state(stem) == 'running':
            raise ToolError(f'{stem} is already being downloaded: follow it with check_gaia_download, or choose '
                            f'another name for other sources')
        if source_ids is not None:
            _write_ids(path, source_ids)
        try:
            gb.validate_inputs(path, id_column, sampling=gb.parse_sampling(*sampling) if sampling else None,
                               release=release)
        except (OSError, ValueError) as e:
            raise ToolError(str(e)) from e
        _start(stem, args)
    return _wait(stem)


@server.tool(annotations=ToolAnnotations(title='Check a Gaia download', read_only_hint=True, open_world_hint=False))
def check_gaia_download(
        download: Annotated[str, Field(description='The download returned by download_gaia_spectra')]
) -> Dict[str, Any]:
    """
    Progress of a download started with download_gaia_spectra, and its files once finished. Waits up to 20 seconds for
    it to finish. For long downloads, tell the user how far it is instead of checking again and again.
    """
    return _wait(_known(download))


@server.tool(annotations=ToolAnnotations(title='Stop a Gaia download', read_only_hint=False, destructive_hint=False,
                                         idempotent_hint=True, open_world_hint=False))
def stop_gaia_download(
        download: Annotated[str, Field(description='The download returned by download_gaia_spectra')]
) -> Dict[str, Any]:
    """Stops a download: requests in progress finish (this can take minutes), then the spectra so far are saved"""
    stem = _known(download)
    if _state(stem) == 'running':
        with open(stem + '_download.stop', 'w'):
            pass
    return _describe(stem)


def _known(download: str) -> str:
    stem = os.path.abspath(os.path.expanduser(download))
    if not os.path.exists(stem + '_download.json'):
        raise ToolError(f'There is no download {download}: use the one download_gaia_spectra returned')
    return stem


def _write_ids(path: str, source_ids: List[str]):
    """Saves the source IDs as a csv, which may exist already only if it has the same ones (to resume)"""
    text = '\n'.join(['source_id', *source_ids]) + '\n'
    try:
        with open(path, 'x') as f:
            f.write(text)
    except FileExistsError:
        with open(path) as f:
            if f.read() != text:
                raise ToolError(f'{path} already exists with other sources: choose another name') from None


def _start(stem: str, args: List[str]):
    """Starts gaiaxpy-batch with args in the background, writing to <stem>_download.log"""
    if os.path.exists(stem + '_download.stop'):
        os.remove(stem + '_download.stop')
    _write_job(stem, {'args': args, 'started': time.time(), 'status': None})
    # apart from this process, so that closing the assistant does not end it
    detached = {'creationflags': subprocess.CREATE_NO_WINDOW} if os.name == 'nt' else {'start_new_session': True}
    with open(stem + '_download.log', 'w') as logfile:
        # -P: without importing Python files that happen to be in the folder of the sources
        subprocess.Popen([sys.executable, '-P', '-m', 'gaiaxpy_batch_mcp', stem], stdin=subprocess.DEVNULL,
                         stdout=logfile, stderr=logfile, cwd=os.path.dirname(stem), **detached)


def _write_job(stem: str, job: Dict[str, Any]):
    path = stem + '_download.json'
    with open(path + '.tmp', 'w') as f:
        json.dump(job, f)
    for attempt in range(20):
        try:
            return os.replace(path + '.tmp', path)
        except PermissionError:  # Windows, while _state is reading it
            if attempt == 19:
                raise
            time.sleep(0.1)


def _read_job(stem: str) -> Dict[str, Any]:
    with open(stem + '_download.json') as f:
        return json.load(f)


def _state(stem: str) -> Optional[str]:
    """running, one of STATES, killed (e.g. by a restart), or None if there is no such download"""
    path = stem + '_download.json'
    if not os.path.exists(path):
        return None
    status = _read_job(stem)['status']
    if status is not None:
        return STATES.get(status, 'failed')
    return 'running' if time.time() - os.path.getmtime(path) < DEAD_AFTER else 'killed'


def _wait(stem: str) -> Dict[str, Any]:
    """The description of a download when it finishes, or after WAIT if it is still running"""
    deadline = time.monotonic() + WAIT
    while _state(stem) == 'running' and time.monotonic() < deadline:
        time.sleep(0.5)
    return _describe(stem)


def _outputs(stem: str) -> List[str]:
    """The files that a download has saved, without those of earlier downloads of the same name"""
    job = _read_job(stem)
    epoch = '--epoch' in job['args']
    folder, prefix = os.path.split(stem + ('_XP_epochs' if epoch else '_XP_spectra'))
    paths = [os.path.join(folder, name) for name in sorted(os.listdir(folder)) if name.startswith(prefix)]
    # the epoch table also has what earlier runs finished; 2 s is the coarsest resolution of file times
    paths = [path for path in paths if os.path.isfile(path)
             and (epoch or os.path.getmtime(path) >= job['started'] - 2)]
    perobject = os.path.join(folder, 'outputspectra')
    return paths + [perobject] * (bool(paths) and '-o' in job['args'] and os.path.isdir(perobject))


def _describe(stem: str) -> Dict[str, Any]:
    """The state, progress, files and last messages of a download"""
    state = _state(stem)
    with open(stem + '_download.log', errors='replace') as f:
        lines = re.split(r'[\r\n]+', ANSI_PATTERN.sub('', f.read()))
    progress = [match for match in map(PROGRESS_PATTERN.match, lines) if match]
    messages = [PROGRESS_PATTERN.sub('', line, count=1).strip() for line in lines]
    result = {'download': stem, 'state': state, 'messages': [line for line in messages if line][-LOG_LINES:]}
    if progress:
        result['progress'] = f'{progress[-1].group(1)} of {progress[-1].group(2)}'
    if state != 'running':
        result['files'] = _outputs(stem)
    if state in ('incomplete', 'killed', 'stopped'):
        args = _read_job(stem)['args']
        failed = [path for path in result.get('files', []) if path.endswith('_failed.csv')]
        if '--epoch' in args or '--bulk' in args:
            result['next'] = 'To resume, call download_gaia_spectra again with the same arguments'
        elif failed:
            result['next'] = f'For the sources that are missing, use {failed[0]} as input_file'
        else:
            result['next'] = 'Nothing was saved: call download_gaia_spectra again with the same arguments'
    return result


def run_job(stem: str):
    """The background process of a download: runs gaiaxpy-batch, showing signs of life, and records its exit status"""
    job, stop = _read_job(stem), stem + '_download.stop'
    finished, stopped = threading.Event(), threading.Event()

    def ignore(signum, frame):
        """Of SIGINT, except while downloading, when gaiaxpy-batch handles it: so that no output is cut short"""

    def heartbeat():
        while not finished.wait(HEARTBEAT):
            os.utime(stem + '_download.json')
            # only once, as a second Ctrl-C makes gaiaxpy-batch quit without saving
            if os.path.exists(stop) and not stopped.is_set() and signal.getsignal(signal.SIGINT) is not ignore:
                stopped.set()
                signal.raise_signal(signal.SIGINT)

    signal.signal(signal.SIGINT, ignore)
    thread = threading.Thread(target=heartbeat, daemon=True)
    thread.start()
    job['status'] = 2  # unless it gets to the end
    try:
        gb.main(job['args'])
        job['status'] = 0
    except SystemExit as e:
        job['status'] = STOPPED if stopped.is_set() else e.code
    finally:
        finished.set()
        thread.join()
        if os.path.exists(stop):
            os.remove(stop)
        _write_job(stem, job)


def main():
    """Runs the server over stdio, until the assistant that started it closes it"""
    # the server sends what is printed (as astroquery does) to stderr, but only what is flushed before it ends
    sys.stdout.reconfigure(line_buffering=True)
    gb.astroquery_log.setLevel('ERROR')
    server.run()


if __name__ == '__main__':
    run_job(sys.argv[1])
