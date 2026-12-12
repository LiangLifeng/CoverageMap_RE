"""Opt-in native chunk/tail, cleanup, failure isolation and resume acceptance."""
import csv
import gzip
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pytest
from bin.result_storage import read_text, artifact_path
from test_raw_query_vnext import _fixture

NEXTFLOW = os.environ.get('COVERAGEMAP_TEST_NEXTFLOW')
pytestmark = pytest.mark.skipif(not NEXTFLOW, reason='Set COVERAGEMAP_TEST_NEXTFLOW for native tests')
ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize('level', ['lossless', 'compact'])
def test_chunk_tail_error_retry_and_cleanup(tmp_path, level):
    _fixture(tmp_path)
    bad = tmp_path / 'bad.bam'
    bad.write_text('broken bam')
    with (tmp_path / 'queries.tsv').open('a', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t')
        writer.writerow(['bad', 'GCF_1.1', '0.5', str(bad)])
        writer.writerow(['third', 'GCF_1.1', '0.5', str(tmp_path / 'query.bam')])
    scratch = tmp_path / 'scratch'
    scratch.mkdir()
    override = tmp_path / 'local.config'
    override.write_text('conda.enabled=false\n' +
                        f"env.PATH='{Path(sys.executable).parent}:'+System.getenv('PATH')\n")
    base = [NEXTFLOW, '-C', f'{ROOT}/raw_query/nextflow.config,{override}',
            'run', str(ROOT / 'raw_query/main.nf'), '-profile', 'local',
            '-work-dir', str(tmp_path / 'work'), '--outdir', str(tmp_path / 'results'),
            '--manifest', str(tmp_path / 'queries.tsv'), '--index', str(tmp_path / 'reference.sqlite'),
            '--query_engine', 'python', '--alpha', '.05', '--window_size', '1', '--reference_draws', '11',
            '--query_cpus', '1', '--min_samples', '0', '--query_chunk_size', '2',
            '--query_tmp_dir', str(scratch), '--diagnostics', 'false', '--result_storage', level]
    environment = dict(os.environ, NXF_SYNTAX_PARSER='v2', PYTHONDONTWRITEBYTECODE='1')
    for number in range(1, 4):
        trace = tmp_path / f'trace-{number}.tsv'
        command = base + ['-with-trace', str(trace)] + (['-resume'] if number > 1 else [])
        completed = subprocess.run(command, cwd=tmp_path, env=environment, text=True,
                                   capture_output=True, timeout=180)
        (tmp_path / f'command-{number}.json').write_text(json.dumps(command, indent=2))
        (tmp_path / f'console-{number}.log').write_text(completed.stdout + completed.stderr)
        assert (completed.returncode != 0) == (number == 1), completed.stdout + completed.stderr
        scores = [r for r in csv.DictReader(trace.open(), delimiter='\t') if 'RAW_QUERY_CHUNK (' in r['name']]
        assert len(scores) == 2, completed.stdout + completed.stderr
        assert [r['status'] for r in sorted(scores, key=lambda r: r['name'])] == (
            ['FAILED', 'COMPLETED'] if number == 1 else
            ['COMPLETED', 'CACHED'] if number == 2 else ['CACHED', 'CACHED'])
        assert not list(scratch.iterdir())
        rows = list(csv.DictReader(gzip.open(tmp_path/'results/collected/summary.tsv.gz','rt'), delimiter='\t'))
        assert [r['query_id'] for r in rows] == ['q00000001', 'q00000002', 'q00000003']
        assert [r['status'] == 'ERROR' for r in rows] == ([False, True, False] if number == 1 else [False]*3)
        for qid in ['q00000001', 'q00000002', 'q00000003']:
            directory = tmp_path / 'results/queries' / qid
            if level == 'compact':
                assert [p.name for p in directory.iterdir()] == ['result.json.gz']
            else:
                assert artifact_path(directory / 'summary.json').is_file()
        if number == 1:
            if level == 'lossless':
                assert artifact_path(tmp_path/'results/failure_audits/q00000002/summary.json').is_file()
            else:
                assert not (tmp_path/'results/failure_audits').exists()
            shutil.copyfile(tmp_path / 'query.bam', bad)
        elif number == 2:
            task = next(r for r in scores if r['status'] == 'COMPLETED')
            receipts = list((tmp_path / 'work').glob('**/chunk_receipts.tsv'))
            assert any([r['reused'] for r in csv.DictReader(path.open(), delimiter='\t')] == ['True','False']
                       for path in receipts)


@pytest.mark.parametrize('level', ['lossless', 'compact'])
def test_chunk_stub_and_invalid_chunk_size(tmp_path, level):
    _fixture(tmp_path)
    override = tmp_path/'local.config'
    override.write_text('conda.enabled=false\n'+f"env.PATH='{Path(sys.executable).parent}:'+System.getenv('PATH')\n")
    base = [NEXTFLOW, '-C', f'{ROOT}/raw_query/nextflow.config,{override}', 'run', str(ROOT/'raw_query/main.nf'),
            '-profile','local','-work-dir',str(tmp_path/'work'),'--outdir',str(tmp_path/'result'),
            '--manifest',str(tmp_path/'queries.tsv'),'--index',str(tmp_path/'reference.sqlite'),
            '--query_engine','python','--alpha','.05','--window_size','1','--query_tmp_dir',str(tmp_path),'--diagnostics','false','--result_storage',level]
    for value in ('0', '1.5'):
        completed=subprocess.run(base+['--query_chunk_size',value],cwd=tmp_path,text=True,capture_output=True,
                                 env=dict(os.environ,NXF_SYNTAX_PARSER='v2'),timeout=120)
        assert completed.returncode != 0
        assert '--query_chunk_size must be a positive integer' in completed.stdout+completed.stderr
    completed=subprocess.run(base+['-stub-run'],cwd=tmp_path,text=True,capture_output=True,
                             env=dict(os.environ,NXF_SYNTAX_PARSER='v2'),timeout=120)
    (tmp_path/'stub.log').write_text(completed.stdout+completed.stderr)
    assert completed.returncode==0,completed.stdout+completed.stderr
    with gzip.open(tmp_path/'result/collected/summary.tsv.gz','rt') as handle:
        assert next(csv.DictReader(handle,delimiter='\t'))['status']=='STUB'
