"""
Tests for gaiaxpy_batch. The archive (astroquery) and GaiaXPy are mocked out except for the tests marked network,
which are deselected by default (run them with pytest -m network).
"""
from io import BytesIO
import logging
import os
import signal
import time
from types import SimpleNamespace
from zipfile import BadZipFile

import numpy as np
import pandas as pd
import pytest
import astropy.units as u
from astropy.io import fits
from astropy.table import MaskedColumn, Table
from gaiaxpy import load_epoch_spectra, wl_to_pwl
import pyarrow as pa
import pyarrow.parquet as pq

import gaiaxpy_batch as gb

BAD = 999  # source ID that makes the archive reject the request (HTTP 400)
BADCAL = 777  # source ID whose downloaded spectrum fails to calibrate
NOXP = 888  # source IDs 800-899 have no XP spectrum
BIG = 6917528443525529728  # a 19 digit source ID, which a float64 cannot hold exactly
DEFAULT_WAVE = np.arange(336., 1021., 2.)  # gaiaxpy.calibrate default sampling


class FakeServer:
    """Stands in for the Gaia archive, counting logins and requests"""

    def __init__(self, maxids=None, transient=0, down_after=None, login_ok=True, expire=0, litter=False):
        self.maxids = maxids  # request size limit
        self.transient = transient  # number of requests that fail with a server error before working
        self.down_after = down_after  # successful requests before the archive goes down
        self.login_ok = login_ok
        self.expire = expire  # number of requests that fail with HTTP 401 (expired session)
        self.litter = litter  # leave a temp_ directory in the working directory, as astroquery does when killed
        self.logins = 0
        self.calls = []
        self.options = None  # load_data arguments of the last request
        self.successes = 0

    def gaiaclass(self, **kwargs):
        return FakeGaia(self)

    def load(self, ids, **options):
        self.calls.append(list(ids))
        self.options = options
        if self.litter:
            os.mkdir(f'temp_{len(self.calls)}')
        if self.down_after is not None and self.successes >= self.down_after:
            raise OSError('Error 503:\nService Unavailable')
        if self.maxids is not None and len(ids) > self.maxids:
            raise OSError(f'Error 500:\nMaximum number of Source Ids reached (max: {self.maxids}, '
                          f'found: {len(ids)})\n\nCannot process request')
        if self.transient:
            self.transient -= 1
            raise BadZipFile('File is not a zip file') if self.transient % 2 else \
                OSError('Error 500:\nCould not open JPA EntityManager for transaction')
        if self.expire:
            self.expire -= 1
            raise OSError('Error 401:\nUnauthorized')
        if BAD in ids:
            raise OSError('Error 400:\nBad request')
        self.successes += 1
        good = [xid for xid in ids if not 800 <= xid < 900]
        if not good:
            return {}
        if options['retrieval_type'] == gb.EPOCH_RETRIEVAL_TYPE:
            return {f'{options["retrieval_type"]}_DATAMODEL_GAIA.xml': [SimpleNamespace(to_table=lambda: epochs(good))]}
        table = SimpleNamespace(to_pandas=lambda: pd.DataFrame({'source_id': good}))
        return {f'{options["retrieval_type"]}_DATAMODEL_GAIA.csv': [table]}


def object_column(values, name):
    column = np.empty(len(values), dtype=object)
    column[:] = [np.ma.array(value) for value in values]
    return MaskedColumn(column, name=name)


def epochs(ids, ntransits=3):
    """The archive's epoch spectra (some columns), latest transit first; the last transit has no RP spectrum"""
    rows = [(xid, BIG + transit) for xid in ids for transit in reversed(range(ntransits))]
    norp = [transit == BIG + ntransits - 1 for _, transit in rows]
    samples = np.arange(60.)
    return Table([
        MaskedColumn([xid for xid, _ in rows], name='source_id', dtype=np.int64),
        MaskedColumn([transit for _, transit in rows], name='transit_id', dtype=np.int64),
        MaskedColumn(np.full(len(rows), 1700.5), name='rp_obs_time', mask=norp, unit='d', description='RP time'),
        object_column([[] if missing else samples * (xid % 1000) for (xid, _), missing in zip(rows, norp)], 'rp_flux'),
        # only source 1 has masked samples: empty arrays are float64 from astropy
        object_column([[3, 4] if xid == 1 and not missing else [] for (xid, _), missing in zip(rows, norp)],
                      'rp_masked_samples')])


class FakeGaia:
    """Stands in for astroquery's GaiaClass"""

    def __init__(self, server):
        self.server = server
        self._TapPlus__isLoggedIn = False
        self._GaiaClass__gaiadata = SimpleNamespace(_TapPlus__isLoggedIn=False)

    def login(self, user=None, password=None):
        self.server.logins += 1
        if self.server.login_ok:  # astroquery does not raise on failure, it just stays logged out
            self._TapPlus__isLoggedIn = True
            self._GaiaClass__gaiadata._TapPlus__isLoggedIn = True

    def load_data(self, ids, **kwargs):
        return self.server.load(ids, **kwargs)


class FakeGaiaXPy:
    """Stands in for gaiaxpy.calibrate and gaiaxpy.convert on downloaded spectra"""

    def __init__(self, error=ValueError):
        self.calls = []
        self.options = None  # keywords of the last call
        self.error = error

    def _check(self, coeffs):
        self.calls.append(list(coeffs.source_id))
        if BADCAL in list(coeffs.source_id):
            raise self.error('bad coefficients')
        return list(coeffs.source_id)

    def calibrate(self, coeffs, sampling=None, **kwargs):
        self.options = kwargs
        ids = self._check(coeffs)
        sampling = DEFAULT_WAVE if sampling is None else sampling
        return pd.DataFrame({'source_id': ids, 'flux': [sampling * xid for xid in ids],
                             'flux_error': [np.ones_like(sampling) for _ in ids]}), sampling

    def convert(self, coeffs, sampling=None, **kwargs):
        self.options = kwargs
        ids = self._check(coeffs)
        rows = [{'source_id': xid, 'xp': xp,
                 'flux': None if xp == 'BP' and 700 <= xid < 710 else sampling.copy(),  # 700-709 have only RP
                 'flux_error': None if xp == 'BP' and 700 <= xid < 710 else np.ones_like(sampling)}
                for xid in ids for xp in ('BP', 'RP')]
        return pd.DataFrame(rows), sampling


def install(monkeypatch, server=None, gaiaxpy=None):
    server = server or FakeServer()
    gaiaxpy = gaiaxpy or FakeGaiaXPy()
    monkeypatch.setattr(gb, 'GaiaClass', server.gaiaclass)
    monkeypatch.setattr(gb, 'calibrate', gaiaxpy.calibrate)
    monkeypatch.setattr(gb, 'convert', gaiaxpy.convert)
    monkeypatch.setattr(gb, 'RETRY_DELAY', 0.)
    return server, gaiaxpy


@pytest.fixture
def archive(monkeypatch):
    server, _ = install(monkeypatch)
    return server


def test_parse_sampling():
    assert np.allclose(gb.parse_sampling('linspace', '600', '1050', '120'), np.linspace(600, 1050, 120))
    assert np.allclose(gb.parse_sampling('arange', 400, 1000, 2), np.arange(400, 1000, 2))
    with pytest.raises(ValueError):
        gb.parse_sampling('__import__("os").system', 1, 2, 3)


def test_sysargs():
    args = gb.sysargs(['-f', 'a.csv', '-s', 'linspace', '600', '1000', '50', '-x', 'bp', '-u', '--retries', '5'])
    assert len(args.sampling) == 50 and args.xp == 'BP' and args.namecol is None
    assert args.chunksize is None and args.retries == 5 and args.retry_delay == gb.RETRY_DELAY
    for bad in (['-c', '0'], ['-w', '0'], ['--retries', '-1'], ['--retry-delay', '-1'], ['--timeout', '0']):
        with pytest.raises(SystemExit):
            gb.sysargs(['-f', 'a.csv'] + bad)
    with pytest.raises(ValueError, match='negative'):
        gb.Archive(retries=-1)


def test_version_single_source():
    import tomllib
    with open(os.path.join(os.path.dirname(gb.__file__), 'pyproject.toml'), 'rb') as f:
        project = tomllib.load(f)
    assert 'version' not in project['project'] and 'version' in project['project']['dynamic']
    assert project['tool']['setuptools']['dynamic']['version'] == {'attr': 'gaiaxpy_batch.__version__'}
    with open(os.path.join(os.path.dirname(gb.__file__), 'CITATION.cff')) as f:  # Zenodo reads this one
        assert f'version: "{gb.__version__}"' in f.read()


def test_get_sampling():
    wave, pwl = gb.get_sampling(np.linspace(340, 640, 30), uncalibrated=True, xp='BP')
    assert np.all(np.diff(pwl) > 0)  # GaiaXPy needs ascending pseudo-wavelength
    assert np.allclose(pwl, wl_to_pwl('BP', wave, 'dr4'))
    assert gb.get_sampling(None) == (None, None)
    with pytest.raises(ValueError):
        gb.get_sampling(np.linspace(300, 1100, 10))
    with pytest.raises(ValueError):
        gb.get_sampling(np.linspace(1000, 600, 10))
    with pytest.raises(ValueError, match='dispersion relation of Gaia DR4'):
        gb.get_sampling(np.linspace(200, 400, 10), uncalibrated=True, xp='RP')
    for release in gb.RETRIEVAL_TYPES:  # default -u grid: GaiaXPy's, within each band's range
        for xp in ('BP', 'RP'):
            wave, pwl = gb.get_sampling(uncalibrated=True, xp=xp, release=release)
            low, high = sorted(gb.pwl_range(xp, release))
            assert np.isin(pwl, gb.DEFAULT_PWL).all() and low <= pwl[0] and pwl[-1] <= high and len(pwl) > 300


def test_is_transient():
    assert gb.is_transient(BadZipFile('File is not a zip file'))
    assert gb.is_transient(OSError('Error 500:\nCould not open JPA EntityManager for transaction'))
    assert gb.is_transient(OSError('Error 503:\nService Unavailable'))
    assert gb.is_transient(TimeoutError('timed out'))
    assert not gb.is_transient(OSError('Error 400:\nBad request'))
    assert gb.http_status(OSError('Error 401:\nUnauthorized')) == 401


def test_short_html():
    page = ('Error 401:\n<!doctype html><html lang="en"><head><title>HTTP Status 401 – Unauthorized</title></head>'
            '<body><h1>HTTP Status 401 – Unauthorized</h1><p><b>Type</b> Status Report</p>'
            '<p><b>Message</b> Credentials expiration</p></body></html>')
    assert gb._short(OSError(page)) == 'OSError: HTTP Status 401 – Unauthorized: Credentials expiration'
    assert gb._short(BadZipFile('File is not a zip file')) == 'BadZipFile: File is not a zip file'


def test_bad_request_bisection(archive):
    ids = list(range(1, 26)) + [BAD]
    stackdf, wave, failed = gb.download_xp(ids, chunksize=10, workers=2)
    assert failed == {BAD: gb.DOWNLOAD_FAILED}
    assert sorted(stackdf.source_id) == list(range(1, 26))
    assert np.allclose(wave, DEFAULT_WAVE)
    assert all(len(f) == len(DEFAULT_WAVE) for f in stackdf.flux)
    assert [BAD] in archive.calls  # split down to the single bad ID


def test_no_xp_not_bisected(archive):
    ids = [1, 2, 801, 802, 802]  # duplicate dropped
    stackdf, wave, failed = gb.download_xp(ids, chunksize=2)
    assert failed == {801: gb.NO_XP, 802: gb.NO_XP} and len(archive.calls) == 2
    with pytest.raises(ValueError, match='No XP spectra found'):
        gb.download_xp([NOXP])


def test_calibration_failure_bisected_locally(monkeypatch):
    server, gaiaxpy = install(monkeypatch)
    stackdf, wave, failed = gb.download_xp([1, 2, BADCAL, 4], chunksize=10)
    assert failed == {BADCAL: gb.CALIBRATION_FAILED} and sorted(stackdf.source_id) == [1, 2, 4]
    assert len(server.calls) == 1  # one download, the splitting happens on the downloaded rows
    assert len(gaiaxpy.calls) > 1


def test_transient_failures_retried(monkeypatch):
    server, _ = install(monkeypatch, FakeServer(transient=2))
    stackdf, wave, failed = gb.download_xp([1, 2, 3], chunksize=10, retries=3)
    assert failed == {} and len(server.calls) == 3  # the same chunk three times, not split
    assert all(call == [1, 2, 3] for call in server.calls)


def test_retries_exhausted(monkeypatch):
    server, _ = install(monkeypatch, FakeServer(transient=2))
    stackdf, wave, failed = gb.download_xp([1, 2, 3, 4], chunksize=2, workers=1, retries=1)
    # the first chunk fails twice and is given up, the second works
    assert failed == {1: gb.DOWNLOAD_FAILED, 2: gb.DOWNLOAD_FAILED} and len(server.calls) == 3
    server, _ = install(monkeypatch, FakeServer(transient=4))
    with pytest.raises(gb.ArchiveError, match='No XP spectra downloaded'):
        gb.download_xp([1, 2, 3, 4], chunksize=2, workers=1, retries=1)
    assert len(server.calls) == 4


def test_archive_down_stops(monkeypatch):
    server, _ = install(monkeypatch, FakeServer(down_after=2))
    stackdf, wave, failed = gb.download_xp(list(range(1, 11)), chunksize=1, workers=1, retries=1)
    assert sorted(stackdf.source_id) == [1, 2]
    reasons = list(failed.values())
    assert reasons.count(gb.DOWNLOAD_FAILED) == gb.ABORT_AFTER
    assert reasons.count(gb.NOT_ATTEMPTED) == 10 - 2 - gb.ABORT_AFTER
    assert len(server.calls) == 2 + gb.ABORT_AFTER * 2  # no requests after stopping
    server, _ = install(monkeypatch, FakeServer(down_after=0))
    with pytest.raises(gb.ArchiveUnavailable):
        gb.download_xp(list(range(1, 11)), chunksize=1, workers=1, retries=0)


def test_login_once_per_worker(monkeypatch):
    server, _ = install(monkeypatch)
    stackdf, wave, failed = gb.download_xp(list(range(1, 13)), chunksize=2, workers=2, username='me', password='pw')
    assert failed == {} and len(server.calls) == 6 and 1 <= server.logins <= 2


def test_login_failure_stops(monkeypatch):
    server, _ = install(monkeypatch, FakeServer(login_ok=False))
    with pytest.raises(gb.ArchiveUnavailable, match='Could not log in'):
        gb.download_xp(list(range(1, 7)), chunksize=2, workers=1, username='me', password='pw', retries=2)
    assert server.logins == 3 and server.calls == []


def test_expired_session_logs_in_again(monkeypatch):
    server, _ = install(monkeypatch, FakeServer(expire=1))
    start = time.monotonic()
    # one worker, so the logins are its first and the one after the expiry, whatever the thread timing
    stackdf, wave, failed = gb.download_xp([1, 2], username='me', password='pw', retry_delay=100, workers=1)
    assert failed == {} and server.logins == 2
    assert time.monotonic() - start < 10  # logged in again straight away, not after the 100 s retry delay


def test_default_chunksize_and_workers(monkeypatch):
    server, _ = install(monkeypatch)
    gb.download_xp(list(range(1000, 2000)))
    assert max(len(call) for call in server.calls) == gb.ANONYMOUS_CHUNKSIZE
    server, _ = install(monkeypatch)
    gb.download_xp(list(range(1000, 11000)), username='me', password='pw', workers=10)
    assert max(len(call) for call in server.calls) == gb.LOGGED_IN_CHUNKSIZE
    assert server.logins <= gb.LOGGED_IN_MAX_WORKERS
    server, _ = install(monkeypatch)  # fewer sources than workers times the chunk size: spread over the workers
    gb.download_xp(list(range(1000, 2000)), username='me', password='pw', workers=4)
    assert [len(call) for call in server.calls] == [250] * 4
    server, _ = install(monkeypatch)  # unless the chunk size is given
    gb.download_xp(list(range(1000, 2000)), username='me', password='pw', workers=4, chunksize=1000)
    assert [len(call) for call in server.calls] == [1000]


def test_interrupt_keeps_finished(monkeypatch):
    server, _ = install(monkeypatch)
    load = server.load

    def slow_after_first(ids, **options):  # otherwise one worker can finish all 20 chunks before the interrupt
        if len(server.calls) == 1:
            for _ in range(2):  # twice at once, as from timeout -s INT
                signal.raise_signal(signal.SIGINT)
        if server.calls:
            time.sleep(0.2)
        return load(ids, **options)

    server.load = slow_after_first
    stackdf, wave, failed = gb.download_xp(list(range(1, 21)), chunksize=1, workers=1)
    assert len(stackdf) >= 2 and len(stackdf) + len(failed) == 20
    assert set(failed.values()) == {gb.NOT_ATTEMPTED}
    assert signal.getsignal(signal.SIGINT) is signal.default_int_handler


def test_second_interrupt_quits(monkeypatch):
    quits = []
    monkeypatch.setattr(gb.os, '_exit', quits.append)
    with gb._catch_interrupt() as interrupt:
        signal.raise_signal(signal.SIGINT)
        assert interrupt.time is not None and not quits
        interrupt.time -= 2
        signal.raise_signal(signal.SIGINT)
    assert quits == [130]
    monkeypatch.setattr(gb.signal, 'getsignal', lambda signum: signal.SIG_IGN)  # ignored signals stay ignored
    with gb._catch_interrupt(), pytest.raises(KeyboardInterrupt):  # not handled: python's own handler
        signal.raise_signal(signal.SIGINT)


def test_archive_limit(monkeypatch):
    server, _ = install(monkeypatch, FakeServer(maxids=3))
    ids = list(range(1, 21)) + [BAD]
    stackdf, wave, failed = gb.download_xp(ids, chunksize=10, workers=1)
    assert failed == {BAD: gb.DOWNLOAD_FAILED} and sorted(stackdf.source_id) == list(range(1, 21))
    assert all(len(call) <= 3 for call in server.calls[1:])  # only the first request is too large
    assert len(server.calls) <= 1 + 7 + 2  # one rejection, then chunks of 3, plus the bad chunk


def test_fatal_error_not_retried(monkeypatch):
    server, gaiaxpy = install(monkeypatch, gaiaxpy=FakeGaiaXPy(error=TypeError))
    with pytest.raises(TypeError):
        gb.download_xp([1, 2, BADCAL, 4], chunksize=10)
    assert len(gaiaxpy.calls) == 1


def test_fits_units(archive, tmp_path):
    for uncalibrated, unit in ((False, 'W m-2 nm-1'), (True, 'electron/s')):
        fname = str(tmp_path / f'ids{uncalibrated}.csv')
        pd.DataFrame({'source_id': [1]}).to_csv(fname, index=False)
        gb.batch(fname, outputstyle='fits', anonymous=True, uncalibrated=uncalibrated,
                 sampling=np.linspace(650, 1000, 20))
        header = fits.getheader(str(tmp_path / 'outputspectra' / 'GaiaDR4_1.fits'), 1)
        assert header['TUNIT1'] == 'nm' and header['SOURCEID'] == 1
        if uncalibrated:
            assert header['TUNIT2'] == header['TUNIT3'] == unit
        else:
            assert u.Unit(header['TUNIT2'], format='fits') == u.Unit(unit, format='fits')


def test_convert_bp_ascending(archive):
    stackdf, wave, failed = gb.download_xp([1, 2], uncalibrated=True, xp='BP', sampling=np.linspace(340, 640, 50))
    assert np.all(np.diff(wave) > 0)
    for flux in stackdf.flux:  # the fake flux is the pseudo-wavelength, so it should follow the wavelengths
        assert np.allclose(flux, wl_to_pwl('BP', wave, 'dr4'))
    stackdf, wave, failed = gb.download_xp([1, 2], uncalibrated=True, xp='RP')  # default sampling
    assert np.all(np.diff(wave) > 0) and 630 < wave[0] and wave[-1] < 1025  # RP's range


@pytest.mark.parametrize('outputstyle', ['txt', 'fits'])
@pytest.mark.parametrize('namecol', [None, 'shortname'])
def test_batch_saves(archive, tmp_path, outputstyle, namecol):
    fname = str(tmp_path / 'ids.csv')
    pd.DataFrame({'source_id': [1, 2, 3, NOXP], 'shortname': ['alice', 'bob', 'charles', 'dave']}).to_csv(fname,
                                                                                                          index=False)
    sampling = np.linspace(400, 1000, 1500)  # more than numpy's 1000 element summarisation threshold
    combdf = gb.batch(fname, sampling=sampling, outputstyle=outputstyle, namecol=namecol, anonymous=True,
                      chunksize=2)
    assert len(combdf) == 4 and combdf.flux.isna().sum() == 1 and combdf.attrs['incomplete'] == 0
    cut = pd.read_csv(fname.replace('.csv', '_XP_spectra_cut.csv'))
    assert len(cut) == 3
    assert np.allclose(gb.str2float(cut.flux.iloc[0]), sampling * cut.source_id.iloc[0])
    failedcsv = pd.read_csv(fname.replace('.csv', '_XP_spectra_failed.csv'))
    assert failedcsv.source_id.tolist() == [NOXP] and failedcsv.reason.tolist() == [gb.NO_XP]
    outdir = tmp_path / 'outputspectra'
    files = sorted(os.listdir(outdir))
    expected = ['alice', 'bob', 'charles'] if namecol else ['GaiaDR4_1', 'GaiaDR4_2', 'GaiaDR4_3']
    assert files == [f'{name}.{outputstyle}' for name in expected]
    path = str(outdir / files[0])
    if outputstyle == 'txt':
        arr = np.loadtxt(path)
    else:
        t = Table.read(path)
        assert t.meta['SOURCEID'] == 1 and str(t['wave'].unit) == 'nm'
        arr = np.array([t['wave'], t['flux'], t['fluxerror']]).T
    assert arr.shape == (len(sampling), 3) and np.allclose(arr[:, 0], sampling)


def test_batch_incomplete(monkeypatch, tmp_path):
    install(monkeypatch, FakeServer(down_after=1))
    fname = str(tmp_path / 'ids.csv')
    pd.DataFrame({'source_id': list(range(1, 9))}).to_csv(fname, index=False)
    combdf = gb.batch(fname, anonymous=True, chunksize=1, workers=1, retries=0)
    failedcsv = pd.read_csv(fname.replace('.csv', '_XP_spectra_failed.csv'))
    assert combdf.attrs['incomplete'] == 7 == len(failedcsv)
    install(monkeypatch)  # the archive is back
    combdf = gb.batch(fname.replace('.csv', '_XP_spectra_failed.csv'), anonymous=True)  # the failed csv is an input
    assert combdf.flux.notna().sum() == 7 and combdf.attrs['incomplete'] == 0


def test_other_id_column(archive, tmp_path):
    fname = str(tmp_path / 'ids.csv')
    pd.DataFrame({'gaia_id': [1, 2], 'name': ['a', 'b']}).to_csv(fname, index=False)
    combdf = gb.batch(fname, idcolname='gaia_id', anonymous=True)
    assert combdf.flux.notna().all()


@pytest.mark.network
@pytest.mark.parametrize('release, nspectra', [('dr3', 2), ('dr4', 3)])  # the last source has no DR3 XP spectrum
def test_live_archive(tmp_path, release, nspectra):
    fname = str(tmp_path / 'ids.csv')
    pd.DataFrame({'source_id': [138877256416618112, 142522579844473600, 923972363019345536]}).to_csv(fname,
                                                                                                     index=False)
    combdf = gb.batch(fname, outputstyle='fits', anonymous=True, release=release)
    assert combdf.flux.notna().sum() == nspectra and combdf.attrs['incomplete'] == 0
    assert len(os.listdir(tmp_path / 'outputspectra')) == nspectra


def test_read_ids():
    values = pd.Series([str(BIG), None, 'Gaia DR4 138877256416618112', 'gaia dr4 5', 'abc', '1.3887e+17', ' 42 ',
                        '99999999999999999999'])
    ids = gb.read_ids(values)
    assert ids.iloc[0] == BIG and ids.iloc[2] == 138877256416618112 and ids.iloc[3] == 5 and ids.iloc[6] == 42
    assert ids[[1, 4, 5, 7]].isna().all()
    dr4 = gb.read_ids(pd.Series(['Gaia DR4 7', 'Gaia DR3 8', '9']), 'dr4')
    assert dr4.iloc[0] == 7 and pd.isna(dr4.iloc[1]) and dr4.iloc[2] == 9


@pytest.mark.parametrize('release, retrieval_type', [('dr3', 'XP_CONTINUOUS'), ('dr4', 'MEAN_SPECTRUM_XP')])
def test_release(monkeypatch, tmp_path, release, retrieval_type):
    server, gaiaxpy = install(monkeypatch)
    fname = tmp_path / 'ids.csv'
    fname.write_text('source_id\n1\n')
    gb.main(['-a', '-f', str(fname), '-o', 'fits', '-r', release.upper()])
    assert server.options['retrieval_type'] == retrieval_type
    assert server.options['data_release'] == f'Gaia {release.upper()}'
    assert gaiaxpy.options['release'] == release
    header = fits.getheader(str(tmp_path / 'outputspectra' / f'Gaia{release.upper()}_1.fits'), 1)
    assert header['RELEASE'] == f'Gaia {release.upper()}'


def test_batch_blank_and_prefixed_ids(archive, tmp_path):
    fname = tmp_path / 'ids.csv'
    fname.write_text(f'source_id,name\n{BIG},a\n,b\nGaia DR4 1001,c\nabc,d\n')
    combdf = gb.batch(str(fname), anonymous=True)
    assert sorted(set(sum(archive.calls, []))) == [1001, BIG]  # the 19 digit ID survived a blank row exactly
    assert combdf.source_id.tolist()[0] == BIG and combdf.flux.notna().sum() == 2
    failedcsv = pd.read_csv(tmp_path / 'ids_XP_spectra_failed.csv', keep_default_na=False)
    assert sorted(failedcsv.source_id.astype(str)) == ['', 'abc'] and set(failedcsv.reason) == {gb.INVALID_ID}
    assert combdf.attrs['incomplete'] == 0


def test_output_names():
    assert gb.output_names('a/data.csv.d/ids.CSV') == ('a/data.csv.d/ids_XP_spectra.csv',
                                                       'a/data.csv.d/ids_XP_spectra_cut.csv',
                                                       'a/data.csv.d/ids_XP_spectra_failed.csv')


def test_validate_inputs_before_download(archive, tmp_path):
    fname = tmp_path / 'ids.csv'
    fname.write_text('gaia_id,name\n1,a\n')
    with pytest.raises(FileNotFoundError):
        gb.batch(str(tmp_path / 'missing.csv'), anonymous=True)
    txt = tmp_path / 'ids.txt'
    txt.write_text('source_id\n1\n')
    with pytest.raises(ValueError, match='must be a csv'):
        gb.batch(str(txt), anonymous=True)
    with pytest.raises(ValueError, match="'source_id' not found.*-i"):
        gb.batch(str(fname), anonymous=True)
    with pytest.raises(ValueError, match="'shortname' not found.*-n"):
        gb.batch(str(fname), idcolname='gaia_id', namecol='shortname', anonymous=True)
    with pytest.raises(ValueError, match='fits or txt'):
        gb.batch(str(fname), idcolname='gaia_id', outputstyle='png', anonymous=True)
    with pytest.raises(ValueError, match='no points'):
        gb.batch(str(fname), idcolname='gaia_id', sampling=gb.parse_sampling('arange', 900, 600, 2), anonymous=True)
    assert archive.calls == []  # nothing was downloaded for any of these
    nocsv = tmp_path / 'blank.csv'
    nocsv.write_text('source_id\nabc\n')
    with pytest.raises(ValueError, match='No valid Gaia DR4 source IDs'):
        gb.batch(str(nocsv), anonymous=True)


@pytest.mark.skipif(os.name != 'posix' or os.geteuid() == 0, reason='needs file permissions')
def test_validate_read_only_output(tmp_path):
    fname = tmp_path / 'ids.csv'
    fname.write_text('source_id\n1\n')
    tmp_path.chmod(0o500)
    try:
        with pytest.raises(PermissionError, match='Cannot write'):
            gb.validate_inputs(str(fname))
    finally:
        tmp_path.chmod(0o700)


def test_partial_spectra_warned(monkeypatch, tmp_path, caplog):
    gaiaxpy = FakeGaiaXPy()
    real = gaiaxpy.calibrate

    def rp_only(coeffs, sampling=None, **kwargs):  # source 2 has only an RP spectrum: NaN in the blue
        df, sampling = real(coeffs, sampling, **kwargs)
        df['flux'] = [np.where(sampling < 640, np.nan, f) if xid == 2 else f for xid, f in zip(df.source_id, df.flux)]
        return df, sampling

    gaiaxpy.calibrate = rp_only
    install(monkeypatch, gaiaxpy=gaiaxpy)
    monkeypatch.setattr(gb.log, 'propagate', True)
    fname = tmp_path / 'ids.csv'
    fname.write_text('source_id\n1\n2\n3\n')
    combdf = gb.batch(str(fname), anonymous=True)
    assert combdf.flux.notna().all() and combdf.attrs['incomplete'] == 0  # still successes
    assert '1 of the spectra are partial' in caplog.text


def test_x_without_u_warns(archive, tmp_path, monkeypatch, caplog):
    monkeypatch.setattr(gb.log, 'propagate', True)
    fname = tmp_path / 'ids.csv'
    fname.write_text('source_id\n1\n')
    gb.batch(str(fname), xp='BP', anonymous=True)
    assert 'only applies to uncalibrated' in caplog.text


def test_object_names():
    ids = pd.Series([1, 2, 3, 4, 5, 6])
    names = pd.Series(['a/b c', None, 'dup', 'dup', ' ', '../x'])
    assert gb.object_names(ids, names) == ['a_b_c', 'GaiaDR4_2', 'dup_3', 'dup_4', 'GaiaDR4_5', 'x']
    assert gb.object_names(ids) == [f'GaiaDR4_{i}' for i in range(1, 7)]


def test_batch_unsafe_and_duplicate_names(archive, tmp_path):
    fname = tmp_path / 'ids.csv'
    fname.write_text('source_id,name\n1,a/b\n2,\n3,dup\n4,dup\n1,a/b\n')
    gb.batch(str(fname), namecol='name', outputstyle='fits', anonymous=True)
    files = sorted(os.listdir(tmp_path / 'outputspectra'))
    assert files == ['GaiaDR4_2.fits', 'a_b.fits', 'dup_3.fits', 'dup_4.fits']  # source 1 listed twice, saved once
    assert fits.getheader(str(tmp_path / 'outputspectra' / 'a_b.fits'), 1)['OBJECT'] == 'a/b'


def test_temp_dirs_kept_out_of_cwd(monkeypatch, tmp_path):
    install(monkeypatch, FakeServer(litter=True))
    monkeypatch.chdir(tmp_path)
    gb.download_xp([1, 2, 3], chunksize=1)
    assert os.getcwd() == str(tmp_path) and not [d for d in os.listdir(tmp_path) if d.startswith('temp_')]


@pytest.mark.skipif(os.name != 'posix' or os.geteuid() == 0, reason='needs file permissions')
def test_read_only_cwd(monkeypatch, tmp_path):
    install(monkeypatch, FakeServer(litter=True))
    readonly = tmp_path / 'readonly'
    readonly.mkdir()
    monkeypatch.chdir(readonly)
    readonly.chmod(0o500)
    try:
        stackdf, wave, failed = gb.download_xp([1, 2], chunksize=1)
    finally:
        readonly.chmod(0o700)
    assert failed == {} and len(stackdf) == 2


def test_missing_band(archive):
    stackdf, wave, failed = gb.download_xp([1, 700], uncalibrated=True, xp='BP')
    assert failed == {700: 'no BP spectrum'} and stackdf.source_id.tolist() == [1]
    stackdf, wave, failed = gb.download_xp([1, 700], uncalibrated=True, xp='RP')
    assert failed == {} and len(stackdf) == 2


def test_credentials(monkeypatch):
    assert gb.get_credentials(anonymous=True) == (None, None)
    monkeypatch.setenv('GAIA_USERNAME', 'envuser')
    monkeypatch.setenv('GAIA_PASSWORD', 'envpw')
    assert gb.get_credentials() == ('envuser', 'envpw')
    assert gb.get_credentials('me', 'pw') == ('me', 'pw')
    monkeypatch.delenv('GAIA_USERNAME')
    monkeypatch.delenv('GAIA_PASSWORD')
    monkeypatch.setattr('builtins.input', lambda prompt: 'typed')
    monkeypatch.setattr(gb, 'getpass', lambda prompt: 'secret')
    assert gb.get_credentials() == ('typed', 'secret')

    def no_terminal(prompt):
        raise EOFError

    monkeypatch.setattr('builtins.input', no_terminal)
    with pytest.raises(ValueError, match='GAIA_USERNAME'):
        gb.get_credentials()


def test_main_exit_codes(monkeypatch, tmp_path):
    fname = tmp_path / 'ids.csv'
    pd.DataFrame({'source_id': list(range(1, 7))}).to_csv(fname, index=False)
    install(monkeypatch)
    assert gb.main(['-a', '-f', str(fname), '-o', 'txt']) is None  # status 0
    assert len(os.listdir(tmp_path / 'outputspectra')) == 6
    install(monkeypatch, FakeServer(down_after=2))
    with pytest.raises(SystemExit) as exit_info:
        gb.main(['-a', '-f', str(fname), '-c', '1', '-w', '1', '--retries', '0'])
    assert exit_info.value.code == 1
    install(monkeypatch, FakeServer(down_after=0))
    with pytest.raises(SystemExit) as exit_info:
        gb.main(['-a', '-f', str(fname), '-c', '1', '-w', '1', '--retries', '0'])
    assert exit_info.value.code == 2
    with pytest.raises(SystemExit) as exit_info:
        gb.main(['-a', '-f', str(fname), '-i', 'gaia_id'])
    assert exit_info.value.code == 2
    monkeypatch.setenv('GAIA_USERNAME', 'me')
    monkeypatch.setenv('GAIA_PASSWORD', 'pw')
    server, _ = install(monkeypatch)
    assert gb.main(['-f', str(fname), '-v']) is None and server.logins >= 1


def test_console_formatter():
    formatter = gb.ConsoleFormatter()
    record = logging.LogRecord('gaiaxpy_batch', logging.INFO, __file__, 1, 'done %d', (3,), None)
    assert formatter.format(record) == 'done 3'
    record.levelno, record.levelname = logging.WARNING, 'WARNING'
    assert formatter.format(record) == 'WARNING: done 3'


class FakeBulk:
    """Stands in for the DR4 bulk files: url -> (smallest, largest source ID); 800-899 have no XP spectrum"""

    def __init__(self, files, broken=()):
        self.files = files
        self.broken = set(broken)  # files whose download always fails with a server error
        self.rows = []  # files downloaded

    def install(self, monkeypatch):
        monkeypatch.setattr(gb, 'bulk_files', lambda: list(self.files))
        monkeypatch.setattr(gb, 'bulk_range', lambda url: self.files[url])
        monkeypatch.setattr(gb, 'bulk_rows', self.load)

    def load(self, url, ids):
        self.rows.append(url)
        if url in self.broken:
            raise OSError('HTTP Error 503: Service Unavailable')
        low, high = self.files[url]
        return pd.DataFrame({'source_id': [xid for xid in ids if low <= xid <= high and not 800 <= xid < 900]})


def test_bulk(monkeypatch, tmp_path):
    bulk = FakeBulk({'a': (1, 100), 'b': (101, 200), 'c': (801, 900), 'd': (901, 1000)})
    bulk.install(monkeypatch)
    install(monkeypatch)
    fname = tmp_path / 'ids.csv'
    fname.write_text('source_id\n5\nGaia DR4 150\n850\n5000\n')
    combdf = gb.batch(str(fname), bulk=True, outputstyle='fits')
    assert sorted(bulk.rows) == ['a', 'b', 'c']  # d has none of the sources, so is not downloaded
    assert combdf.flux.notna().tolist() == [True, True, False, False]
    failed = pd.read_csv(tmp_path / 'ids_XP_spectra_failed.csv')
    assert failed.reason.tolist() == [gb.NO_XP, gb.NO_XP] and combdf.attrs['incomplete'] == 0
    assert sorted(os.listdir(tmp_path / 'outputspectra')) == ['GaiaDR4_150.fits', 'GaiaDR4_5.fits']
    assert not (tmp_path / 'ids_XP_bulk').exists()  # removed once everything is saved
    with pytest.raises(ValueError, match='only available for Gaia DR4'):
        gb.batch(str(fname), bulk=True, release='dr3')


def test_bulk_large_ids(monkeypatch, tmp_path):
    """19 digit IDs survive files without failures and files without wanted sources (float64 would round them)"""
    big = 5408194644152797443
    bulk = FakeBulk({'a': (big, big + 10), 'b': (1, 100)})  # b has none of the sources
    bulk.install(monkeypatch)
    install(monkeypatch)
    fname = tmp_path / 'ids.csv'
    fname.write_text(f'source_id\n{big}\n{big + 1}\n')
    combdf = gb.batch(str(fname), bulk=True)
    assert combdf.flux.notna().all() and combdf.attrs['incomplete'] == 0
    assert not (tmp_path / 'ids_XP_spectra_failed.csv').exists() or \
        pd.read_csv(tmp_path / 'ids_XP_spectra_failed.csv').empty


def test_bulk_float_ids_refused(monkeypatch, tmp_path):
    """Results saved with float source IDs (by version 0f06763 under pandas 3) are refused, not mismatched"""
    bulk = FakeBulk({'a': (1, 100)})
    bulk.install(monkeypatch)
    install(monkeypatch)
    fname = tmp_path / 'ids.csv'
    fname.write_text('source_id\n5\n')
    partdir = tmp_path / 'ids_XP_bulk'
    partdir.mkdir()
    pd.DataFrame({'source_id': [5.0], 'reason': [gb.NO_XP]}).to_parquet(partdir / 'a')
    with pytest.raises(ValueError, match='float source IDs'):
        gb.batch(str(fname), bulk=True)


def test_bulk_resume(monkeypatch, tmp_path):
    bulk = FakeBulk({'a': (1, 100), 'b': (101, 200), 'c': (201, 300)}, broken={'b'})
    bulk.install(monkeypatch)
    install(monkeypatch)
    fname = tmp_path / 'ids.csv'
    fname.write_text('source_id\n5\n150\n250\n')
    combdf = gb.batch(str(fname), bulk=True, retries=1)
    assert combdf.attrs['incomplete'] == 1 and combdf.flux.notna().sum() == 2
    assert sorted(os.listdir(tmp_path / 'ids_XP_bulk')) == ['a', 'c', 'options.json', 'sampling.npy']  # not b
    with pytest.raises(ValueError, match='other options'):
        gb.batch(str(fname), bulk=True, sampling=np.linspace(600, 1000, 10))
    bulk.broken.clear()
    bulk.rows.clear()
    combdf = gb.batch(str(fname), bulk=True)
    assert bulk.rows == ['b'] and combdf.flux.notna().sum() == 3 and combdf.attrs['incomplete'] == 0
    assert not (tmp_path / 'ids_XP_bulk').exists()


def test_bulk_http(monkeypatch):
    import io
    import pyarrow as pa
    buffer = io.BytesIO()  # a small parquet file of two row groups, as the bulk files are
    pq.write_table(pa.table({'source_id': np.arange(10, 30, dtype=np.int64), 'x': np.arange(20.)}), buffer,
                   row_group_size=10)
    data = buffer.getvalue()
    pages = {'': '<Key>a/1.parquet</Key><Key>a/_sizes.txt</Key><IsTruncated>true</IsTruncated>',
             '&marker=a/1.parquet': '<Key>a/2.parquet</Key><IsTruncated>false</IsTruncated>'}

    def urlopen(request):
        if isinstance(request, str):  # the listing
            page = pages[request.split(gb.BULK_PREFIX, 1)[1]]
            return io.BytesIO(page.encode())
        nbytes = int(request.headers['Range'].split('-')[1])  # bytes=-N: the last N bytes
        return io.BytesIO(data[-nbytes:])

    monkeypatch.setattr(gb, 'urlopen', urlopen)
    assert gb.bulk_files() == [gb.BULK_CDN + 'a/1.parquet', gb.BULK_CDN + 'a/2.parquet']
    assert gb.bulk_range('https://cdn/1.parquet') == (10, 29)  # from the footer alone
    monkeypatch.setattr(gb, 'urlopen', lambda url: io.BytesIO(data))
    assert gb.bulk_rows('https://cdn/1.parquet', [12, 25, 99]).source_id.tolist() == [12, 25]
    pages.clear()
    pages[''] = '<IsTruncated>false</IsTruncated>'
    monkeypatch.setattr(gb, 'urlopen', lambda url: io.BytesIO(pages[''].encode()))
    with pytest.raises(gb.ArchiveError, match='No bulk XP files'):
        gb.bulk_files()


@pytest.mark.parametrize('table', ['parquet', 'fits'])
def test_table(archive, tmp_path, table):
    import json
    fname = tmp_path / 'ids.csv'
    fname.write_text(f'source_id,name\n{BIG},a\n2,b\n850,c\n')
    wave = np.linspace(650, 1000, 20)
    combdf = gb.batch(str(fname), anonymous=True, table=table, sampling=wave)
    assert sorted(os.listdir(tmp_path)) == ['ids.csv', f'ids_XP_spectra.{table}', 'ids_XP_spectra_failed.csv']
    path = str(tmp_path / f'ids_XP_spectra.{table}')
    if table == 'parquet':
        df = pd.read_parquet(path)
        meta = pq.read_schema(path).metadata
        assert np.allclose(json.loads(meta[b'wavelength']), wave) and meta[b'release'] == b'Gaia DR4'
        flux = np.vstack(df.flux.to_numpy())
    else:
        with fits.open(path) as hdus:
            assert np.allclose(hdus['WAVELENGTH'].data, wave) and hdus['SPECTRA'].header['RELEASE'] == 'Gaia DR4'
            df = Table(hdus['SPECTRA'].data)
            flux = np.asarray(df['flux'])
    assert list(df['source_id']) == [BIG, 2] and list(df['name']) == ['a', 'b']  # only sources with spectra
    assert flux.dtype.kind == 'f' and flux.dtype.itemsize == 4 and flux.shape == (2, 20)  # float32
    assert np.allclose(flux, np.vstack(combdf.flux.dropna().to_numpy()), rtol=1e-6)


@pytest.mark.parametrize('table', ['parquet', 'fits'])
def test_unpack(archive, tmp_path, table):
    direct, packed = tmp_path / 'direct', tmp_path / 'packed'
    for folder in (direct, packed):
        folder.mkdir()
        (folder / 'ids.csv').write_text('source_id,name\n1,a\n2,\n850,c\n')
    gb.batch(str(direct / 'ids.csv'), anonymous=True, outputstyle='fits', namecol='name')
    gb.batch(str(packed / 'ids.csv'), anonymous=True, table=table)
    gb.unpack_main(['-f', str(packed / f'ids_XP_spectra.{table}'), '-n', 'name'])
    files = sorted(os.listdir(direct / 'outputspectra'))
    assert files == sorted(os.listdir(packed / 'outputspectra')) == ['GaiaDR4_2.fits', 'a.fits']
    for name in files:  # the same files as gaiaxpy-batch -o fits, to float32 precision
        a, b = (fits.getdata(str(folder / 'outputspectra' / name), 1) for folder in (direct, packed))
        assert np.array_equal(a['wave'], b['wave']) and np.allclose(a['flux'], b['flux'], rtol=1e-6)
        ha, hb = (fits.getheader(str(folder / 'outputspectra' / name), 1) for folder in (direct, packed))
        assert all(ha[key] == hb[key] for key in ('SOURCEID', 'OBJECT', 'XPMODE', 'RELEASE', 'TUNIT2'))
    gb.unpack(str(packed / f'ids_XP_spectra.{table}'), 'txt')
    assert os.path.exists(packed / 'outputspectra' / 'GaiaDR4_1.txt')
    with pytest.raises(SystemExit):
        gb.unpack_main(['-f', str(packed / 'ids.csv')])  # not a table
    with pytest.raises(SystemExit):
        gb.unpack_main(['-f', str(packed / f'ids_XP_spectra.{table}'), '-n', 'nosuch'])


def test_table_uncalibrated_fits(archive, tmp_path):
    fname = tmp_path / 'ids.csv'
    fname.write_text('source_id\n1\n')
    gb.batch(str(fname), anonymous=True, table='fits', uncalibrated=True)
    header = fits.getheader(str(tmp_path / 'ids_XP_spectra.fits'), 'SPECTRA')
    assert header['XPMODE'] == 'convert RP'
    assert [header[key] for key in header if key.startswith('TUNIT')] == ['electron/s', 'electron/s']
    with pytest.raises(ValueError, match='parquet or fits'):
        gb.save_table(pd.DataFrame({'flux': [], 'flux_error': []}), 'x', np.ones(2), 'hdf5')


def test_output_size_guard(archive, monkeypatch, tmp_path):
    assert gb.output_size(1_700_000, 120, table='parquet') < 2e9  # float32 flux and error, no csvs
    assert 30e9 < gb.output_size(1_700_000, 120, 'fits') < 40e9  # as measured: ~6.4 GB per csv, ~11 kB per fits
    fname = tmp_path / 'ids.csv'
    fname.write_text('source_id\n1\n2\n')
    monkeypatch.setattr(gb.shutil, 'disk_usage', lambda path: SimpleNamespace(free=1000))
    with pytest.raises(OSError, match='only 0.0 GB is free'):
        gb.batch(str(fname), anonymous=True, outputstyle='fits')
    assert archive.calls == []  # stopped before downloading


def test_votable_input(archive, tmp_path):
    fname = str(tmp_path / 'ids.vot')
    Table({'source_id': np.array([BIG, 2], dtype=np.int64), 'teff': [2900., 3000.]}).write(fname, format='votable')
    combdf = gb.batch(fname, anonymous=True)
    assert combdf.source_id.tolist() == [BIG, 2] and combdf.flux.notna().all() and 'teff' in combdf
    assert os.path.exists(tmp_path / 'ids_XP_spectra.csv')


def epoch_input(tmp_path, ids):
    fname = str(tmp_path / 'ids.csv')
    pd.DataFrame({'source_id': ids}).to_csv(fname, index=False)
    return fname


def test_epochs(archive, tmp_path):
    fname = epoch_input(tmp_path, [2, 1, NOXP, BIG + 1, 2, 'abc'])
    fnameout, failed = gb.batch_epochs(fname, anonymous=True, chunksize=1)
    assert archive.options['retrieval_type'] == 'EPOCH_SPECTRUM_XP' and archive.options['format'] == 'votable'
    assert archive.options['data_release'] == 'Gaia DR4'
    assert fnameout == str(tmp_path / 'ids_XP_epochs.parquet')
    assert failed == {NOXP: gb.NO_XP, 'abc': gb.INVALID_ID}
    df = pd.read_parquet(fnameout)
    assert len(df) == 9 and set(df.source_id) == {1, 2, BIG + 1}  # exact 19 digit IDs
    for _, transits in df.groupby('source_id'):
        assert list(transits.transit_id) == [BIG, BIG + 1, BIG + 2]
        assert list(transits.rp_flux.map(len)) == [60, 60, 0] and list(transits.rp_obs_time.isna()) == [0, 0, 1]
    assert list(df[df.source_id == 1].rp_masked_samples.iloc[0]) == [3, 4]
    schema = pq.read_schema(fnameout)
    assert schema.field('rp_obs_time').metadata == {b'unit': b'd', b'description': b'RP time'}
    assert schema.field('rp_masked_samples').type == pa.list_(pa.int16())
    assert schema.metadata[b'release'] == b'Gaia DR4'
    assert sorted(os.listdir(tmp_path)) == ['ids.csv', 'ids_XP_epochs.parquet', 'ids_XP_epochs_failed.csv']


def test_epochs_resume(monkeypatch, tmp_path):
    server, _ = install(monkeypatch, FakeServer(down_after=2))
    fname = epoch_input(tmp_path, [1, NOXP, 3, 4])
    options = dict(anonymous=True, chunksize=1, workers=1, retries=0)
    fnameout, failed = gb.batch_epochs(fname, **options)
    assert failed == {NOXP: gb.NO_XP, 3: gb.DOWNLOAD_FAILED, 4: gb.DOWNLOAD_FAILED}
    assert set(pd.read_parquet(fnameout).source_id) == {1}
    server.down_after, server.calls = None, []
    fnameout, failed = gb.batch_epochs(fname, **options)
    assert server.calls == [[3], [4]]  # not the source found to have no spectra either
    assert failed == {NOXP: gb.NO_XP} and set(pd.read_parquet(fnameout).source_id) == {1, 3, 4}
    assert not (tmp_path / 'ids_XP_epochs_parts').exists()


def test_epochs_other_list(monkeypatch, tmp_path, caplog):
    server, _ = install(monkeypatch)
    out, parts = str(tmp_path / 'out.parquet'), str(tmp_path / 'parts')
    gb.download_epochs([1, 2], out, parts)
    server.calls = []
    monkeypatch.setattr(gb.log, 'propagate', True)
    assert gb.download_epochs([2, 3], out, parts) == {}  # 1 was removed, or its ID was damaged
    assert server.calls == [[3]] and list(pd.read_parquet(out).source_id) == [1] * 3 + [2] * 3 + [3] * 3
    assert '1 sources downloaded earlier (e.g. 1) are not in this list' in caplog.text


def test_epochs_parts_left_behind(monkeypatch, tmp_path):
    install(monkeypatch)
    out, parts = str(tmp_path / 'out.parquet'), str(tmp_path / 'parts')
    with monkeypatch.context() as m:  # killed after writing the table, before deleting the parts
        m.setattr(gb.shutil, 'rmtree', lambda *args, **kwargs: None)
        gb.download_epochs([1, 2], out, parts, chunksize=2)
    assert os.listdir(parts)
    gb.download_epochs([1, 2, 3], out, parts)
    assert list(pd.read_parquet(out).source_id) == [1] * 3 + [2] * 3 + [3] * 3  # no transit twice


def test_epochs_rerun_keeps_table(monkeypatch, tmp_path):
    server, _ = install(monkeypatch)
    fname = epoch_input(tmp_path, [1, 2, NOXP])
    options = dict(anonymous=True, chunksize=1, workers=1, retries=0)
    fnameout, _ = gb.batch_epochs(fname, **options)
    server.calls, server.down_after = [], 0  # the archive goes down
    assert gb.batch_epochs(fname, **options)[1] == {NOXP: gb.NO_XP} and not server.calls
    epoch_input(tmp_path, [1, 2, NOXP, 3])
    assert gb.batch_epochs(fname, **options)[1] == {NOXP: gb.NO_XP, 3: gb.DOWNLOAD_FAILED}
    assert set(pd.read_parquet(fnameout).source_id) == {1, 2}
    pd.DataFrame({'source_id': [1]}).to_parquet(fnameout)
    with pytest.raises(ValueError, match='not written by'):
        gb.batch_epochs(fname, **options)


def failing_server(monkeypatch, bad):
    """A fake archive that always answers requests for the source IDs in bad with a server error"""
    server, _ = install(monkeypatch)
    load = server.load

    def failing(ids, **options):
        if bad & set(ids):
            server.calls.append(list(ids))
            raise OSError('Error 500:\nServer error')
        return load(ids, **options)

    server.load = failing
    return server


def test_epochs_failures_go_last(monkeypatch, tmp_path):
    bad = {1, 2, 3, 4, 5, 6}
    server = failing_server(monkeypatch, bad)
    fname = epoch_input(tmp_path, range(1, 10))
    options = dict(anonymous=True, chunksize=1, workers=1, retries=0)
    with pytest.raises(gb.ArchiveError, match='3 download failed, 6 not attempted'):  # three failures stop it
        gb.batch_epochs(fname, **options)
    with pytest.raises(gb.ArchiveError):
        gb.batch_epochs(fname, **options)
    fnameout, failed = gb.batch_epochs(fname, **options)
    assert set(failed) == bad and set(pd.read_parquet(fnameout).source_id) == {7, 8, 9}
    assert [xid for call in server.calls for xid in call] == [1, 2, 3, 4, 5, 6, 7, 8, 9, 1, 2, 3]
    bad.discard(5)  # recovers, and is reached although the others still fail
    assert set(gb.batch_epochs(fname, **options)[1]) == {1, 2, 3, 4, 6}


def test_epochs_space(monkeypatch, tmp_path):
    install(monkeypatch)
    sizes = []
    monkeypatch.setattr(gb, 'check_space', lambda size, directory: sizes.append(size / gb.EPOCH_BYTES))
    for ids in ([1, 2], [1, 2, 3]):
        gb.download_epochs(ids, str(tmp_path / 'out.parquet'), str(tmp_path / 'parts'))
    assert sizes == [4, 4]  # the parts of the new sources, and the table
    gb.download_epochs([1, 2, 3], str(tmp_path / 'out.parquet'), str(tmp_path / 'parts'))
    assert len(sizes) == 2 and os.listdir(tmp_path) == ['out.parquet']  # nothing to do


def test_epochs_columns_changed(monkeypatch, tmp_path):
    install(monkeypatch)
    out, parts = str(tmp_path / 'out.parquet'), str(tmp_path / 'parts')
    gb.download_epochs([1], out, parts)
    real = gb.epoch_table
    monkeypatch.setattr(gb, 'epoch_table', lambda table: real(table).drop_columns(['rp_obs_time']))
    with pytest.raises(ValueError, match=r'changed the columns of the epoch spectra \(rp_obs_time\)'):
        gb.download_epochs([1, 2], out, parts)
    assert set(pd.read_parquet(out).source_id) == {1} and '2.parquet' in os.listdir(parts)  # nothing lost

    def refuse(table):
        raise ValueError('Unexpected array column x')
    monkeypatch.setattr(gb, 'epoch_table', refuse)
    with pytest.raises(ValueError, match='column x, in the request for 3'):
        gb.download_epochs([1, 3], out, parts)


def test_epoch_table_nan():
    def read(flux, masked):
        fields = ''.join(f'<FIELD name="{name}" datatype="{kind}"/>' for name, kind in (
            ('source_id', 'long'), ('transit_id', 'long'), ('rp_flux', 'float" arraysize="*'),
            ('rp_masked_samples', 'short" arraysize="*')))
        cells = ''.join(f'<TD>{cell}</TD>' for cell in (BIG + 1, 5, flux, masked))
        xml = f'<VOTABLE version="1.3"><RESOURCE><TABLE>{fields}<DATA><TABLEDATA><TR>{cells}</TR></TABLEDATA></DATA>' \
              f'</TABLE></RESOURCE></VOTABLE>'
        return gb.epoch_table(Table.read(BytesIO(xml.encode()), format='votable'))
    table = read('1 NaN 3', '')
    flux = table['rp_flux'].to_pylist()[0]
    assert flux[0] == 1 and np.isnan(flux[1]) and flux[2] == 3
    assert table['source_id'].to_pylist() == [BIG + 1] and table['rp_masked_samples'].to_pylist() == [[]]
    assert read('1 2 3', '0 2')['rp_masked_samples'].to_pylist() == [[0, 2]]


def test_epochs_nothing(monkeypatch, tmp_path):
    server, _ = install(monkeypatch)
    fname = epoch_input(tmp_path, [NOXP])
    for _ in range(2):  # the second time from what was kept
        with pytest.raises(ValueError, match='No XP spectra found, 1 no XP spectrum'):
            gb.batch_epochs(fname, anonymous=True)
    assert server.calls == [[NOXP]] and not (tmp_path / 'ids_XP_epochs.parquet').exists()


def test_epochs_unexpected_format(monkeypatch, tmp_path):
    install(monkeypatch)
    table = epochs([1])
    table.rename_column('rp_flux', 'rp_new')
    with pytest.raises(ValueError, match='Unexpected array column rp_new'):
        gb.epoch_table(table)
    monkeypatch.setattr(gb, 'epoch_table', lambda table: gb.pa.nothing)  # an error is raised, not a failed download
    with pytest.raises(AttributeError):
        gb.download_epochs([1], str(tmp_path / 'out.parquet'), str(tmp_path / 'parts'))


def test_epochs_main(monkeypatch, tmp_path):
    server, _ = install(monkeypatch)
    fname = epoch_input(tmp_path, range(1, 13))
    gb.main(['-f', fname, '--epoch', '-a', '-w', '2'])
    assert sorted(len(call) for call in server.calls) == [2, 5, 5]
    os.remove(tmp_path / 'ids_XP_epochs.parquet')  # download again
    server.down_after = server.successes + 1
    with pytest.raises(SystemExit) as e:
        gb.main(['-f', fname, '--epoch', '-a', '-w', '1', '--retries', '0'])
    assert e.value.code == 1
    for bad in (['-u'], ['--table', 'fits'], ['--bulk'], ['-r', 'dr3'], ['-s', 'linspace', '600', '1000', '50']):
        with pytest.raises(SystemExit) as e:
            gb.sysargs(['-f', fname, '--epoch'] + bad)
        assert e.value.code == 2
    with pytest.raises(ValueError):
        gb.Archive(release='dr3', epoch=True)


@pytest.mark.network
def test_live_epochs(tmp_path):
    fname = epoch_input(tmp_path, [6727514073835183872])  # some transits lack a BP or RP spectrum
    fnameout, failed = gb.batch_epochs(fname, anonymous=True)
    df = pd.read_parquet(fnameout)
    assert not failed and len(df) >= 43 and set(df.rp_flux.map(len)) == {0, 60}
    assert len(load_epoch_spectra(fnameout, disable_info=True)[6727514073835183872]) == \
        (df.bp_flux.map(len) > 0).sum() + (df.rp_flux.map(len) > 0).sum()


def test_bulk_interrupt_resumes(monkeypatch, tmp_path):
    bulk = FakeBulk({'a': (1, 100), 'b': (101, 200), 'c': (201, 300)})
    bulk.install(monkeypatch)
    install(monkeypatch)
    fname = tmp_path / 'ids.csv'
    fname.write_text('source_id\n5\n150\n250\n')

    def interrupted(url, ids):
        signal.raise_signal(signal.SIGINT)
        time.sleep(1.2)  # until it is noticed, so that the other files are not started
        return bulk.load(url, ids)

    monkeypatch.setattr(gb, 'bulk_rows', interrupted)
    with pytest.raises(KeyboardInterrupt):
        gb.batch(str(fname), bulk=True, workers=1)
    assert bulk.rows == ['a']  # finished and kept
    bulk.install(monkeypatch)
    assert gb.batch(str(fname), bulk=True).flux.notna().sum() == 3 and sorted(bulk.rows) == ['a', 'b', 'c']


def test_batch_refuses_epoch(archive, tmp_path):
    with pytest.raises(ValueError, match='use batch_epochs'):
        gb.batch(epoch_input(tmp_path, [1]), anonymous=True, epoch=True)
    assert not archive.calls


def test_interrupt_with_own_handler(monkeypatch):
    server, _ = install(monkeypatch)
    load = server.load

    def interrupted(ids, **options):
        if len(server.calls) == 1:
            signal.raise_signal(signal.SIGINT)
        time.sleep(0.2)
        return load(ids, **options)

    def handler(signum, frame):
        raise KeyboardInterrupt

    server.load = interrupted
    previous = signal.signal(signal.SIGINT, handler)
    try:
        stackdf, _, failed = gb.download_xp(list(range(1, 21)), chunksize=1, workers=1)
        assert signal.getsignal(signal.SIGINT) is handler
    finally:
        signal.signal(signal.SIGINT, previous)
    assert len(stackdf) >= 2 and set(failed.values()) == {gb.NOT_ATTEMPTED}


def test_bulk_error_stops(monkeypatch, tmp_path):
    bulk = FakeBulk({name: (i * 100 + 1, i * 100 + 99) for i, name in enumerate('abcdefg')})
    bulk.install(monkeypatch)
    install(monkeypatch)

    def missing(url, ids):
        bulk.rows.append(url)
        time.sleep(0.2)
        raise OSError('HTTP Error 404: Not Found')

    monkeypatch.setattr(gb, 'bulk_rows', missing)
    fname = epoch_input(tmp_path, [i * 100 + 5 for i in range(7)])
    with pytest.raises(OSError, match='404'):
        gb.batch(fname, bulk=True, workers=1)
    time.sleep(0.5)
    assert len(bulk.rows) <= 2  # the other files are not started
