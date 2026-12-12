"""Score-level parity, bounded file count and failure-safe compact reuse."""
import csv
import gzip
import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from bin import compact_query_results as compact
from bin import raw_query_chunk as chunk
from bin.raw_cram_query import calculate, collect
from bin.raw_query_outputs import read_rows
from bin.result_storage import read_text
from bin.query_decision_methods import evaluate_saved
from test_raw_query_vnext import _fixture
from test_raw_query_chunk import options


def run_options(tmp_path, spec, level, name):
    opts = options(tmp_path, [spec], name=name + '.tsv')
    opts.result_storage = level
    opts.results_root = tmp_path / name / 'queries'
    opts.failure_root = tmp_path / name / 'failure_audits'
    return opts


@pytest.mark.parametrize('unit', ['read', 'fragment'])
@pytest.mark.parametrize('arm', ['low', 'high'])
def test_full_and_compact_frozen_scores_and_replay(tmp_path, unit, arm):
    spec, _ = _fixture(tmp_path)
    spec['arm'] = arm
    spec['config'].update(sampling_unit=unit, jaccard_methods='normal,empirical,minimum,bootstrap',
                          bootstrap_replicates=100, jaccard_coverage_thresholds='default')
    full = run_options(tmp_path, spec, 'lossless', 'full')
    slim = run_options(tmp_path, spec, 'compact', 'slim')
    assert chunk.run(full) == chunk.run(slim) == 0
    original = full.results_root / spec['query_id']
    actual = slim.results_root / spec['query_id']
    evidence = compact.load(actual)
    assert evidence['result'] == json.loads(read_text(original / 'summary.json'))
    assert evidence['draws'] == read_rows(original / 'draws.tsv.gz')
    assert evidence['null'] == read_rows(original / 'null.tsv.gz')
    assert evidence['methods'] == read_rows(original / 'decision_methods.tsv')
    assert evidence['sensitivity'] == read_rows(original / 'sensitivity.tsv')
    for row, directory in zip(evidence['thresholds'], sorted((original/'jaccard_thresholds').iterdir())[1:], strict=True):
        assert row['draws'] == read_rows(directory / 'draws.tsv.gz')
        assert row['null'] == read_rows(directory / 'null.tsv.gz')
        assert row['summary'] == read_rows(directory / 'summary.tsv')
    method_options = dict(methods=spec['config']['jaccard_methods'], bootstrap_replicates=100)
    assert evaluate_saved(actual, evidence['result'], **method_options) == evaluate_saved(
        original, evidence['result'], **method_options)
    assert list(actual.iterdir()) == [actual / compact.FILE]
    assert not slim.failure_root.exists()
    assert (slim.results_root.parent / compact.PARAMETERS).is_file()
    assert all(p.suffix == '.gz' for p in full.results_root.parent.rglob('*') if p.is_file())
    assert all(p.suffix == '.gz' for p in (full.results_root.parent/'coordinates').rglob('*') if p.is_file())
    with gzip.open(actual / compact.FILE, 'rt') as handle:
        packed = json.load(handle)
    assert not set(compact.COMMON) & set(packed['result'])
    assert 'config' not in packed
    assert evidence['sources'][0]['CramFilePath'] == spec['references'][0]['CramFilePath']


def test_compact_never_writes_arrays_breadth_coordinates_or_process_audits(tmp_path, monkeypatch):
    spec, _ = _fixture(tmp_path)
    spec['config']['result_storage'] = 'compact'
    from bin import raw_cram_query, jaccard_sensitivity
    monkeypatch.setattr(raw_cram_query.np, 'save', lambda *a, **k: pytest.fail('Unexpected NPY write'))
    original_table = __import__('bin.query_manifest', fromlist=['table']).table
    def table(path, *args, **kwargs):
        assert Path(path).name not in ('breadth.tsv.gz', 'zero_unions.tsv.gz', 'windows.tsv')
        return original_table(path, *args, **kwargs)
    monkeypatch.setattr(__import__('bin.query_manifest', fromlist=['table']), 'table', table)
    out = tmp_path / 'score'
    out.mkdir()
    assert calculate(spec, out)['status'] != 'ERROR'
    assert not list(out.glob('*.npy'))
    assert not list(out.glob('*audit*'))
    assert not (out / 'layout.json').exists()


def test_compact_collect_and_reuse_then_reject_corruption(tmp_path):
    spec, _ = _fixture(tmp_path)
    opts = run_options(tmp_path, spec, 'compact', 'slim')
    assert chunk.run(opts) == 0
    opts.receipts = tmp_path / 'resume.tsv'
    assert chunk.run(opts) == 0
    assert list(csv.DictReader(opts.receipts.open(), delimiter='\t'))[0]['reused'] == 'True'
    out = tmp_path / 'collected'
    args = SimpleNamespace(roster=tmp_path/'plan/roster.json', results_root=opts.results_root,
        output=out, require_execution_marker=True, chunk_stub=False, result_storage='compact')
    collect(args)
    assert sorted(p.name for p in out.iterdir()) == [
        'completion.json.gz', 'decision_methods.tsv.gz', 'sensitivity.tsv.gz', 'summary.tsv.gz']
    assert json.loads(read_text(out / 'completion.json'))['ERROR'] == 0
    result = opts.results_root / spec['query_id'] / compact.FILE
    result.write_bytes(result.read_bytes()[:-9])
    opts.receipts = tmp_path / 'corrupted.tsv'
    with pytest.raises(ValueError, match='Invalid compact result'):
        chunk.run(opts)
    args.output = tmp_path / 'invalid-collected'
    with pytest.raises(ValueError, match='Invalid compact result'):
        collect(args)


@pytest.mark.parametrize('state', ['error', 'unscored', 'stub', 'killed'])
def test_compact_failure_unscored_stub_and_killed_receipts(tmp_path, monkeypatch, state):
    spec, _ = _fixture(tmp_path)
    opts = run_options(tmp_path, spec, 'compact', 'slim')
    if state == 'error':
        spec['error'] = 'Synthetic explicit error'
        opts = run_options(tmp_path, spec, 'compact', 'slim')
    elif state == 'unscored':
        spec.update(unscored_status='INSUFFICIENT_REFERENCE_SAMPLES', unscored_reason='too few')
        opts = run_options(tmp_path, spec, 'compact', 'slim')
    elif state == 'stub':
        opts.stub = True
    else:
        monkeypatch.setattr(chunk.subprocess, 'run', lambda *a, **k: SimpleNamespace(returncode=-9))
    assert chunk.run(opts) == (137 if state == 'killed' else 1 if state == 'error' else 0)
    saved = compact.load(opts.results_root / spec['query_id'])
    assert saved['result']['detection_status'] == 'NOT_EVALUATED'
    assert (saved['result']['status'] == 'ERROR') == (state in ('error', 'killed'))
    assert list((opts.results_root/spec['query_id']).iterdir()) == [opts.results_root/spec['query_id']/compact.FILE]
    assert not list(opts.temp_root.iterdir())


def test_shared_parameters_conflicts_and_wrong_query_id(tmp_path):
    spec, _ = _fixture(tmp_path)
    opts = run_options(tmp_path, spec, 'compact', 'slim')
    assert chunk.run(opts) == 0
    target = opts.results_root / spec['query_id']
    original = (target / compact.FILE).read_bytes()
    spec['config']['seed'] += 1
    opts = run_options(tmp_path, spec, 'compact', 'slim')
    with pytest.raises(ValueError, match='Batch parameters/code changed'):
        chunk.run(opts)
    assert (target / compact.FILE).read_bytes() == original
    target.rename(opts.results_root / 'q99999999')
    with pytest.raises(ValueError, match='query identity'):
        compact.load(opts.results_root / 'q99999999')


def test_compact_missing_result_is_not_a_negative(tmp_path):
    spec, _ = _fixture(tmp_path)
    opts = run_options(tmp_path, spec, 'compact', 'slim')
    assert chunk.run(opts) == 0
    (opts.results_root/spec['query_id']/compact.FILE).unlink()
    collect(SimpleNamespace(roster=tmp_path/'plan/roster.json', results_root=opts.results_root,
        output=tmp_path/'collected', require_execution_marker=True, chunk_stub=False, result_storage='compact'))
    row, = read_rows(tmp_path/'collected/summary.tsv')
    assert row['status'] == 'ERROR' and row['detection_status'] == 'NOT_EVALUATED'


@pytest.mark.parametrize('level', ['compact', 'lossless'])
def test_saved_method_cli_from_unrelated_directory_without_source_reads(tmp_path, level):
    import os
    import subprocess
    import sys
    spec, _ = _fixture(tmp_path)
    opts = run_options(tmp_path, spec, level, 'run')
    assert chunk.run(opts) == 0
    # Review must use saved evidence, even when the original alignment is unavailable.
    Path(spec['query']['CramPath']).unlink()
    cwd = tmp_path / 'unrelated'
    cwd.mkdir()
    script = Path(__file__).resolve().parents[1] / 'bin/query_decision_methods.py'
    target = cwd / 'review.tsv.gz'
    environment = dict(os.environ)
    environment.pop('PYTHONPATH', None)
    command = [sys.executable, '-B', str(script), '--run-dir', str(opts.results_root.parent),
               '--out', str(target), '--methods', 'normal,minimum', '--bootstrap-replicates', '100']
    result = subprocess.run(command, cwd=cwd, env=environment, text=True, capture_output=True)
    assert result.returncode == 0, result.stdout + result.stderr
    expected = (compact.load(opts.results_root/spec['query_id'])['methods']
        if level == 'compact' else read_rows(opts.results_root/spec['query_id']/'decision_methods.tsv'))
    actual = read_rows(target)
    # The producer's method table precedes final COMPLETE_WITH_GAPS normalization.
    # Replay uses the final receipt status; statistical values and decisions are identical.
    assert [{k: v for k, v in row.items() if k != 'status'} for row in actual] == [
        {k: v for k, v in row.items() if k != 'status'} for row in expected]
