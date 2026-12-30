"""Tests for gaiaxpy_batch_mcp. SIMBAD, the archive and the download processes are mocked, except in network tests."""
import asyncio
from io import BytesIO
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import threading
import time

from astropy.table import Table
from mcp import Client, StdioServerParameters
import pandas as pd
import pytest

import gaiaxpy_batch as gb
import gaiaxpy_batch_mcp as gm

BARNARD = {'dr3': '4472832130942575872', 'dr4': '4472832822427129472'}
SIMBAD_HEADER = 'main_id,ra,dec,gaia_id\n'


def call(tool, **arguments):
    """The result of a tool, called through the protocol; a ToolError message is raised as a RuntimeError"""
    async def run():
        async with Client(gm.server) as client:
            return await client.call_tool(tool, arguments)
    result = asyncio.run(run())
    if result.is_error:
        raise RuntimeError(result.content[0].text)
    content = result.structured_content
    return content['result'] if set(content) == {'result'} else content


class FakeSimbad:
    def __init__(self, monkeypatch, answers):
        self.answers = answers  # one per request
        self.urls = []
        monkeypatch.setattr(gm, 'urlopen', self)

    def __call__(self, request, timeout):
        self.urls.append(request.full_url)
        answer = self.answers.pop(0)
        if isinstance(answer, Exception):
            raise answer
        return BytesIO(answer.encode())


class FakeJob:
    def __init__(self, table=None, error=None):
        self.table, self.error, self.phases = table, error, ['EXECUTING', 'ERROR' if error else 'COMPLETED']

    def get_phase(self, update):
        return self.phases.pop(0)

    def get_results(self):
        return self.table

    def get_error(self):
        return self.error


def fake_archive(monkeypatch, job):
    queries = []

    class Session:
        def launch_job_async(self, adql, background):
            queries.append(adql)
            return job
    monkeypatch.setattr(gb.Archive, 'session', lambda self: Session())
    monkeypatch.setattr(gm, 'QUERY_POLL', 0.)
    return queries


@pytest.fixture
def popen(monkeypatch):
    """Records the background processes instead of starting them"""
    started = []
    monkeypatch.setattr(gm.subprocess, 'Popen', lambda command, **kwargs: started.append(command))
    monkeypatch.setattr(gm, 'FIRST_WAIT', 0.)
    monkeypatch.delenv('GAIA_USERNAME', raising=False)
    return started


def job_args(download):
    with open(download + '_download.json') as f:
        return json.load(f)['args']


def test_tools_described():
    async def run():
        async with Client(gm.server) as client:
            return (await client.list_tools()).tools
    tools = {tool.name: tool for tool in asyncio.run(run())}
    assert set(tools) == {'find_gaia_sources', 'query_gaia_archive', 'download_gaia_spectra', 'check_gaia_download',
                          'stop_gaia_download'}
    assert all(tool.description and tool.annotations.title for tool in tools.values())
    # it replaces the outputs of an earlier download of the same name
    assert [name for name, tool in tools.items() if tool.annotations.destructive_hint] == ['download_gaia_spectra']


def test_find_converts_to_dr4(monkeypatch):
    simbad = FakeSimbad(monkeypatch, [f"{SIMBAD_HEADER}NAME Barnard's star,269.4,4.6,Gaia DR2 1\n"
                                      f"NAME Barnard's star,269.4,4.6,Gaia DR3 {BARNARD['dr3']}\n"])
    queries = fake_archive(monkeypatch, FakeJob(Table(
        {'dr3_source_id': [int(BARNARD['dr3'])] * 2, 'source_id': [int(BARNARD['dr4']), 7]})))
    found = call('find_gaia_sources', names=["Barnard's star"])[0]
    assert found['source_id'] == BARNARD['dr4'] and BARNARD['dr3'] in found['note'] and found['other_matches'] == ['7']
    assert BARNARD['dr3'] in queries[0] and len(simbad.urls) == 1


def test_find_dr3_and_unknown(monkeypatch):
    fake_archive(monkeypatch, FakeJob(Table({'dr3_source_id': [1], 'source_id': [1]})))
    FakeSimbad(monkeypatch, [f'{SIMBAD_HEADER}x,1,2,Gaia DR3 5\n'])
    assert call('find_gaia_sources', names=['x'], release='dr3')[0]['source_id'] == '5'
    FakeSimbad(monkeypatch, [SIMBAD_HEADER])
    assert 'Not found in SIMBAD' in call('find_gaia_sources', names=['y'])[0]['note']
    FakeSimbad(monkeypatch, [f'{SIMBAD_HEADER}Vega,1,2,\n'])
    assert 'has no Gaia DR4 ID' in call('find_gaia_sources', names=['Vega'])[0]['note']
    same, gone, plain = call('find_gaia_sources', names=['Gaia DR3 1', 'Gaia DR3 2', '3'])
    assert same['source_id'] == '1' and 'note' not in same
    assert gone['source_id'] is None and 'No match in DR4' in gone['note'] and 'Gaia DR3 <number>' in plain['note']


def test_simbad_mirrors(monkeypatch):
    simbad = FakeSimbad(monkeypatch, ['<html>Page unavailable</html>', f'{SIMBAD_HEADER}x,1,2,Gaia DR4 5\n'])
    assert call('find_gaia_sources', names=["it's"])[0]['source_id'] == '5'
    assert [url.split('/')[2] for url in simbad.urls] == list(gm.SIMBAD_SERVERS[:2])
    FakeSimbad(monkeypatch, [OSError('down')] * 3)
    with pytest.raises(RuntimeError, match='SIMBAD is not answering'):
        call('find_gaia_sources', names=['x'])


def test_query(monkeypatch, tmp_path):
    big = 6917528443525529728
    fake_archive(monkeypatch, FakeJob(Table({'source_id': [big, 2], 'g': [1.5, 2.5]})))
    result = call('query_gaia_archive', adql='select', name='q', output_dir=str(tmp_path))
    assert result['rows'] == 2 and result['first_rows'][0]['source_id'] == str(big)
    assert pd.read_csv(result['file']).source_id[0] == big
    with pytest.raises(RuntimeError, match='already exists'):
        call('query_gaia_archive', adql='select', name='q', output_dir=str(tmp_path))
    with pytest.raises(RuntimeError, match='can only have letters'):
        call('query_gaia_archive', adql='select', name='../q', output_dir=str(tmp_path))
    fake_archive(monkeypatch, FakeJob(error='Unknown column "nope" !'))
    with pytest.raises(RuntimeError, match='Unknown column "nope"'):
        call('query_gaia_archive', adql='select nope', name='q2', output_dir=str(tmp_path))
    monkeypatch.setattr(gb.Archive, 'session', lambda self: 1 / 0)
    monkeypatch.setattr(gb.Archive, 'retry', lambda self, func, what: func())
    with pytest.raises(RuntimeError, match='could not run the query'):
        call('query_gaia_archive', adql='select', name='q2', output_dir=str(tmp_path))


def test_download_arguments(popen, monkeypatch, tmp_path):
    ids = ['4472832822427129472', '5']
    result = call('download_gaia_spectra', source_ids=ids, name='a', output_dir=str(tmp_path),
                  wavelength_range=[400, 1000, 2])
    assert result['state'] == 'running' and popen == [[sys.executable, '-m', 'gaiaxpy_batch_mcp', str(tmp_path / 'a')]]
    args = gb.sysargs(job_args(result['download']))
    assert args.anonymous and args.table == 'parquet' and args.release == 'dr4' and not args.epoch
    assert len(args.sampling) == 301 and args.sampling[0] == 400 and args.sampling[-1] == 1000
    assert list(pd.read_csv(tmp_path / 'a.csv', dtype=str).source_id) == ids
    with pytest.raises(RuntimeError, match='already being downloaded'):
        call('download_gaia_spectra', source_ids=ids, name='a', output_dir=str(tmp_path))
    with pytest.raises(RuntimeError, match='other sources'):
        call('download_gaia_spectra', source_ids=['6'], name='a', output_dir=str(tmp_path))
    monkeypatch.setenv('GAIA_USERNAME', 'user')
    monkeypatch.setenv('GAIA_PASSWORD', 'secret')
    result = call('download_gaia_spectra', source_ids=['6'], name='b', output_dir=str(tmp_path), kind='epoch')
    args = gb.sysargs(job_args(result['download']))
    assert args.epoch and not args.anonymous and 'secret' not in str(job_args(result['download']))
    table = tmp_path / 'mine.csv'
    table.write_text('id\n5\n')
    result = call('download_gaia_spectra', input_file=str(table), id_column='id', file_format='fits_per_source',
                  release='dr3', bulk=False)
    args = gb.sysargs(job_args(result['download']))
    assert args.outputstyle == 'fits' and args.release == 'dr3' and args.idcolname == 'id'


@pytest.mark.parametrize('arguments, message', [
    ({}, 'either source_ids or input_file'),
    ({'source_ids': ['1'], 'input_file': 'a.csv'}, 'either source_ids or input_file'),
    ({'source_ids': [4472832822427129472]}, 'string'),  # a number may have been rounded
    ({'source_ids': ['Gaia DR3 1']}, 'pattern'),
    ({'source_ids': ['1'], 'kind': 'epoch', 'release': 'dr3'}, 'only in DR4'),
    ({'source_ids': ['1'], 'wavelength_range': [500, 400, 1]}, 'first < last'),
    ({'source_ids': ['1'], 'wavelength_range': [100, 400, 1]}, 'within 330-1050'),
    ({'input_file': 'missing.csv'}, 'not found'),
])
def test_download_refuses(popen, tmp_path, arguments, message):
    with pytest.raises(RuntimeError, match=message):
        call('download_gaia_spectra', output_dir=str(tmp_path), **arguments)
    assert not popen


def test_check_and_stop(popen, tmp_path):
    stem = call('download_gaia_spectra', source_ids=['1'], name='a', output_dir=str(tmp_path))['download']
    with open(stem + '_download.log', 'w') as f:
        f.write('1 sources\nDownloading:  0%| | 0/9 [00:00<?]\rDownloading: 22%| | 2/9 [00:09<?]\x1b[A\n\n')
    result = call('check_gaia_download', download=stem)
    assert result['progress'] == '2 of 9' and result['messages'] == ['1 sources'] and 'files' not in result
    call('stop_gaia_download', download=stem)
    assert os.path.exists(stem + '_download.stop')
    os.utime(stem + '_download.json', (1, 1))
    assert call('check_gaia_download', download=stem)['state'] == 'killed'
    result = call('download_gaia_spectra', source_ids=['1'], name='a', output_dir=str(tmp_path))  # start again
    assert result['state'] == 'running' and not os.path.exists(stem + '_download.stop') and len(popen) == 2
    with pytest.raises(RuntimeError, match='no download'):
        call('check_gaia_download', download=str(tmp_path / 'b'))


@pytest.mark.parametrize('outcome, state', [(None, 'finished'), (SystemExit(1), 'incomplete'),
                                            (SystemExit(2), 'failed'), (KeyboardInterrupt(), 'stopped')])
def test_run_job(popen, monkeypatch, tmp_path, outcome, state):
    stem = call('download_gaia_spectra', source_ids=['1'], name='a', output_dir=str(tmp_path))['download']
    (tmp_path / 'a_XP_spectra.parquet').touch()

    def main(argv):
        assert argv == job_args(stem)
        if outcome:
            raise outcome
    monkeypatch.setattr(gb, 'main', main)
    gm.run_job(stem)
    result = call('check_gaia_download', download=stem)
    assert result['state'] == state and result['files'] == [str(tmp_path / 'a_XP_spectra.parquet')]
    assert ('next' in result) == (state in ('incomplete', 'stopped'))


def test_run_job_stops_and_shows_life(popen, monkeypatch, tmp_path):
    stem = call('download_gaia_spectra', source_ids=['1'], name='a', output_dir=str(tmp_path))['download']
    os.utime(stem + '_download.json', (1, 1))
    monkeypatch.setattr(gm, 'HEARTBEAT', 0.05)
    states = []

    def main(argv):
        with gb._catch_interrupt() as interrupt:
            time.sleep(0.3)
            states.append(gm._state(stem))
            open(stem + '_download.stop', 'w').close()
            deadline = time.monotonic() + 5
            while interrupt.time is None and time.monotonic() < deadline:
                time.sleep(0.01)
            states.append(interrupt.time is not None)
    monkeypatch.setattr(gb, 'main', main)
    gm.run_job(stem)
    assert states == ['running', True] and signal.getsignal(signal.SIGINT) is signal.default_int_handler
    assert threading.active_count() < 10 and not os.path.exists(stem + '_download.stop')


def test_unexpected_error_is_failed(popen, monkeypatch, tmp_path):
    stem = call('download_gaia_spectra', source_ids=['1'], name='a', output_dir=str(tmp_path))['download']
    monkeypatch.setattr(gb, 'main', lambda argv: 1 / 0)
    with pytest.raises(ZeroDivisionError):  # in the log
        gm.run_job(stem)
    assert gm._state(stem) == 'failed'


def test_server_process(tmp_path):
    """The real command: only the protocol on stdout, although importing astroquery prints notices"""
    async def run():
        parameters = StdioServerParameters(command=sys.executable, args=['-m', 'gaiaxpy_batch', 'mcp'])
        async with Client(parameters) as client:
            return await client.list_tools()
    assert len(asyncio.run(run()).tools) == 5
    done = subprocess.run([sys.executable, '-m', 'gaiaxpy_batch', 'mcp'], input='', capture_output=True, text=True,
                          timeout=60)
    assert done.stdout == '' and done.returncode == 0


def test_versions_agree():
    """The files that repeat the version, which are published on release"""
    root = Path(__file__).parents[1]
    listing = json.loads((root / 'server.json').read_text())
    assert listing['version'] == listing['packages'][0]['version'] == gb.__version__
    assert f'version: "{gb.__version__}"' in (root / 'CITATION.cff').read_text()
    assert f"mcp-name: {listing['name']} -->" in (root / 'README.md').read_text()


@pytest.mark.network
def test_live_names_and_query(tmp_path):
    found = call('find_gaia_sources', names=["Barnard's star"])[0]
    assert found['source_id'] == BARNARD['dr4']
    with pytest.raises(RuntimeError, match='nope'):
        call('query_gaia_archive', adql='select nope from gaiadr4.gaia_source', name='q', output_dir=str(tmp_path))
