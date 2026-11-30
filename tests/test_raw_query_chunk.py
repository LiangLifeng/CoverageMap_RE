"""Chunk scheduling preserves per-query science and clears scratch before the next query."""
import base64
import csv
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from bin import raw_query_chunk as chunk
from bin.raw_cram_query import score, collect
from bin.result_storage import read_text, artifact_path
from test_raw_query_vnext import _fixture


def options(tmp_path, specs, *, name='receipts.tsv'):
    payloads = tmp_path / ('payloads-' + name)
    payloads.write_text(''.join(base64.b64encode(json.dumps(s).encode()).decode() + '\n' for s in specs))
    scratch = tmp_path / 'scratch'
    scratch.mkdir(exist_ok=True)
    return SimpleNamespace(payloads=payloads, results_root=tmp_path / 'results',
                           failure_root=tmp_path / 'failures', temp_root=scratch,
                           threads=1, stub=False, receipts=tmp_path / name, result_storage="lossless")


def test_actual_results_equal_single_query_and_cleanup(tmp_path):
    spec, _ = _fixture(tmp_path)
    original = tmp_path / 'original.json'
    original.write_text(json.dumps(spec))
    baseline = tmp_path / 'baseline'
    assert score(SimpleNamespace(spec=original, output=baseline, stub=False)) == 0
    opts = options(tmp_path, [spec])
    sentinel = opts.temp_root / 'someone-elses-file'
    sentinel.write_text('keep')
    assert chunk.run(opts) == 0
    actual = opts.results_root / spec['query_id']
    from bin.result_storage import open_array, export_legacy
    for path in baseline.rglob('*.npy'):
        with open_array(actual, path.name, scratch_dir=opts.temp_root) as array:
            np.testing.assert_array_equal(np.load(path), array)
    exported = tmp_path / 'exported'
    export_legacy(actual, exported)
    for path in baseline.rglob('*'):
        if path.is_file():
            assert path.read_bytes() == (exported / path.relative_to(baseline)).read_bytes()
    for name in ('decision_methods.tsv', 'sensitivity.tsv', 'summary.tsv'):
        assert read_text(actual / name) == (baseline / name).read_text()
    assert list(opts.temp_root.iterdir()) == [sentinel]
    # The runner never deletes or writes into an existing shared cache.
    before = sorted(Path(spec['config']['geometry_cache_dir']).glob('*'))
    opts.receipts = tmp_path / 'resumed.tsv'
    assert chunk.run(opts) == 0
    assert list(csv.DictReader(opts.receipts.open(), delimiter='\t'))[0]['reused'] == 'True'
    assert sorted(Path(spec['config']['geometry_cache_dir']).glob('*')) == before


def test_storage_mode_and_missing_manifest_never_reuse_success(tmp_path):
    spec, _ = _fixture(tmp_path)
    opts = options(tmp_path,[spec])
    assert chunk.run(opts) == 0
    opts.result_storage = 'compact'
    opts.receipts = tmp_path/'wrong-mode.tsv'
    with pytest.raises(ValueError,match='identity changed|parameters/code changed'):
        chunk.run(opts)
    opts.result_storage = 'lossless'
    opts.receipts = tmp_path/'missing-manifest.tsv'
    artifact_path(opts.results_root/spec['query_id']/'result_storage.json').unlink()
    with pytest.raises(ValueError,match='Missing result storage manifest'):
        chunk.run(opts)


def test_collector_rejects_missing_compressed_evidence(tmp_path):
    spec, _ = _fixture(tmp_path)
    opts = options(tmp_path,[spec])
    assert chunk.run(opts) == 0
    (opts.results_root/spec['query_id']/'reference_windows.npy.gz').unlink()
    with pytest.raises(FileNotFoundError):
        collect(SimpleNamespace(roster=tmp_path/'plan/roster.json', results_root=opts.results_root,
                output=tmp_path/'collected', require_execution_marker=True, chunk_stub=False))


def test_cleanup_happens_before_next_child_and_failed_query_continues(tmp_path, monkeypatch):
    spec, _ = _fixture(tmp_path)
    specs = [json.loads(json.dumps(spec)) for _ in range(3)]
    for number, item in enumerate(specs, 1):
        item['query_id'] = f'q{number:08d}'
    opts = options(tmp_path, specs)
    previous = []

    def child(command, cwd, env, stdout, stderr):
        assert all(not path.exists() for path in previous)
        previous.append(cwd)
        assert Path(env['TMPDIR']).parent == cwd
        (cwd / 'geometry').mkdir()
        (cwd / 'geometry/cache.npz').write_bytes(b'temporary')
        row = json.loads((cwd / 'spec.json').read_text())
        out = Path(command[command.index('--output') + 1])
        out.mkdir()
        bad = row['query_id'] == 'q00000002'
        (out / 'summary.json').write_text(json.dumps(dict(query_id=row['query_id'],
            status='ERROR' if bad else 'COMPLETE', detection_status='NOT_EVALUATED')))
        (out / 'decision_methods.tsv').write_text('method\nnormal\n')
        return SimpleNamespace(returncode=1 if bad else 0)

    monkeypatch.setattr(chunk.subprocess, 'run', child)
    assert chunk.run(opts) == 1
    assert len(previous) == 3
    assert not list(opts.temp_root.iterdir())
    assert artifact_path(opts.failure_root / 'q00000002/summary.json').is_file()
    opts.receipts = tmp_path / 'retry.tsv'
    assert chunk.run(opts) == 1
    assert len(previous) == 4  # Healthy queries survived the failed chunk and were reused.
    assert [r['reused'] for r in csv.DictReader(opts.receipts.open(), delimiter='\t')] == ['True','False','True']


def test_copy_failure_cleans_only_owned_scratch(tmp_path, monkeypatch):
    spec, _ = _fixture(tmp_path)
    opts = options(tmp_path, [spec])
    sentinel = opts.temp_root / 'not-ours'
    sentinel.write_text('keep')
    monkeypatch.setattr(chunk.shutil, 'copytree', lambda *a, **k: (_ for _ in ()).throw(OSError('quota')))
    with pytest.raises(OSError, match='quota'):
        chunk.run(opts)
    assert list(opts.temp_root.iterdir()) == [sentinel]


def test_changed_identity_never_overwrites_existing_result(tmp_path):
    spec, _ = _fixture(tmp_path)
    opts = options(tmp_path, [spec])
    assert chunk.run(opts) == 0
    original = read_text(opts.results_root / spec['query_id'] / 'execution.json')
    spec['config']['seed'] += 1
    opts = options(tmp_path, [spec], name='changed.tsv')
    with pytest.raises(ValueError, match='identity changed|parameters/code changed'):
        chunk.run(opts)
    assert read_text(opts.results_root / spec['query_id'] / 'execution.json') == original


def test_collector_rejects_stale_or_partial_query_commit(tmp_path):
    spec, _ = _fixture(tmp_path)
    opts = options(tmp_path, [spec])
    assert chunk.run(opts) == 0
    roster = tmp_path / 'plan/roster.json'
    rows = json.loads(roster.read_text())
    rows[0]['query_spec_identity'] = 'not-the-current-plan'
    roster.write_text(json.dumps(rows))
    collect(SimpleNamespace(roster=roster, results_root=opts.results_root, output=tmp_path/'collected',
                            require_execution_marker=True, chunk_stub=False))
    saved = json.loads((tmp_path/'collected/summary.json').read_text())[0]
    assert saved['status'] == 'ERROR' and saved['detection_status'] == 'NOT_EVALUATED'
    methods = list(csv.DictReader((tmp_path/'collected/decision_methods.tsv').open(), delimiter='\t'))
    assert all(row['detection_status']=='NOT_EVALUATED' for row in methods)


def test_child_killed_before_receipt_is_error_and_temp_is_cleaned(tmp_path, monkeypatch):
    spec, _ = _fixture(tmp_path)
    opts = options(tmp_path, [spec])
    monkeypatch.setattr(chunk.subprocess, 'run', lambda *a, **k: SimpleNamespace(returncode=-9))
    assert chunk.run(opts) == 137
    row = json.loads(read_text(opts.results_root/spec['query_id']/'summary.json'))
    assert row['status']=='ERROR' and row['detection_status']=='NOT_EVALUATED'
    assert not list(opts.temp_root.iterdir())


def test_real_score_error_is_collectable(tmp_path):
    spec, _ = _fixture(tmp_path)
    Path(spec['query']['CramPath']).write_text('broken input')
    opts = options(tmp_path, [spec])
    assert chunk.run(opts) == 1
    collect(SimpleNamespace(roster=tmp_path/'plan/roster.json', results_root=opts.results_root,
                            output=tmp_path/'collected', require_execution_marker=True, chunk_stub=False))
    completion = json.loads((tmp_path/'collected/completion.json').read_text())
    assert completion['ERROR'] == 1 and completion['completion_status']=='PARTIAL_FAILURE'
    assert not list(opts.temp_root.iterdir())


@pytest.mark.parametrize('ids', [[], ['../../oops'], ['q00000001', 'q00000001']])
def test_invalid_chunk_rejected_before_output(tmp_path, ids):
    opts = options(tmp_path, [dict(query_id=qid) for qid in ids])
    with pytest.raises(ValueError):
        chunk.run(opts)
    assert not opts.results_root.exists()
