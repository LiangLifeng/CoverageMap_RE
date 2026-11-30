"""Combined-depth sampling truth, unchanged defaults and portable engine acceptance."""
import base64
import copy
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
from types import SimpleNamespace

import numpy as np
import pysam
import pytest

from bin.coverage_core import canonical_reference, read_reference, dense_coverage
from bin.raw_cram_pool import extract_once
from bin.raw_cram_query import plan, calculate, score, stamp, rng
from bin.raw_query_outputs import read_rows
from test_raw_query_vnext import _fixture


def _source(path, m5, pairs, phase=0):
    """R1:R2 aligned mass is exactly 2:1; positions cover the entire tiny genome."""
    with pysam.AlignmentFile(path, 'wb', header={
            'HD': {'VN': '1.6'}, 'SQ': [{'SN': 'chr1', 'LN': 400, 'M5': m5}]}) as handle:
        for i in range(pairs):
            for mate, size in ((1, 20), (2, 10)):
                read = pysam.AlignedSegment()
                read.query_name = f'pair{i}'
                read.flag = 1 | (64 if mate == 1 else 128)
                read.reference_id = 0
                read.reference_start = (17*i + mate*31 + phase) % (400-size)
                read.mapping_quality = 60
                read.cigarstring = f'{size}M'
                read.query_sequence = 'A'*size
                handle.write(read)


def high_fixture(tmp_path, unit='read'):
    spec, m5 = _fixture(tmp_path)
    _source(spec['query']['CramPath'], m5, 120)
    _source(spec['references'][0]['CramFilePath'], m5, 180, 7)
    spec['stamps'] = {path: stamp(path) for path in spec['stamps']}
    spec['query']['Depth'] = '10'
    spec['arm'] = 'high'
    spec['config'].update(high_depth_mode='matched', high_target_depth=5,
                          sampling_unit=unit, sampling_tolerance_bp=15,
                          jaccard_methods='normal,empirical,minimum,bootstrap',
                          jaccard_coverage_thresholds='default')
    return spec


def _oracle_ids(pool, ids, generator, target):
    # Independent exhaustive prefix minimization, followed by dense base coverage.
    order = generator.permutation(ids)
    mass = np.cumsum(pool.unit_bases[order])
    return order[:int(np.argmin(np.abs(mass-target)))+1]


@pytest.mark.parametrize('unit', ['read', 'fragment'])
def test_matched_five_x_dense_truth_and_reproducibility(tmp_path, unit):
    spec = high_fixture(tmp_path, unit)
    layout = canonical_reference(read_reference(spec['fna']))
    query, _, _ = extract_once(spec['query']['CramPath'], layout, sampling_unit=unit, strict_reference=True)
    ref, _, _ = extract_once(spec['references'][0]['CramFilePath'], layout, sampling_unit=unit, strict_reference=True)
    # 400bp*5x=2000bp total; original query mass is 3600bp, with a 2:1 mate ratio.
    roles = query.unit_mate_sides
    allocations = [('read1', 'read1', np.flatnonzero(roles == 1), 1333, 5),
                   ('read2', 'read2', np.flatnonzero(roles == 2), 667, 5)] if unit == 'read' else [
                   ('paired', 'both', np.arange(len(query)), 2000, 10)]
    expected_arms = []
    for name, side, ids, requested, slots in allocations:
        generator, _ = rng(401, spec['query_id'], 'query', 'GCF_1.1', 'high-query-units', name)
        selected = _oracle_ids(query, ids, generator, requested)
        expected_arms.extend([(side, selected)]*slots)
    selected_query = np.concatenate([expected_arms[i][1] for i in ([0, 5] if unit == 'read' else [0])])
    assert len(np.unique(selected_query)) == len(selected_query)
    if unit == 'fragment':
        assert np.all(query.unit_read_counts[selected_query] == 2)
    outputs, summaries = [], []
    for name in ('cold', 'warm'):
        output = tmp_path/name
        output.mkdir()
        summaries.append(calculate(spec, output))
        outputs.append(output)
    summary = summaries[0]
    assert summary['arm'] == 'high'
    assert summary['input_query_depth'] == 9
    assert summary['query_target_bases'] == 2000
    assert abs(summary['actual_query_depth']-5) <= 15/400
    assert summary['query_sampling']['within_tolerance']
    assert summary['query_sampling'] == summaries[1]['query_sampling']
    np.testing.assert_array_equal(np.load(outputs[0]/'query_windows.npy'), dense_coverage(query, selected_query))
    assert summary['query_sampling_selected_ids_sha256'] == hashlib.sha256(
        query.source_unit_ids[selected_query].astype('<i8').tobytes()).hexdigest()
    if unit == 'read':
        assert [r['target_bases'] for r in summary['query_sampling']['arms']] == [1333, 667]
        assert summary['query_read1_bases']+summary['query_read2_bases'] == round(summary['actual_query_depth']*400)
        assert summary['query_read1_bases']/summary['query_read2_bases'] == 2
    draws = read_rows(outputs[0]/'draws.tsv.gz')
    matrix = np.load(outputs[0]/'reference_windows.npy')
    for i, (side, qids) in enumerate(expected_arms):
        ids = np.flatnonzero(ref.unit_mate_sides == (1 if side == 'read1' else 2)) if side != 'both' else np.arange(len(ref))
        generator, _ = rng(401, spec['query_id'], 'query', 'GCF_1.1', 'read-units', i)
        target = int(query.unit_bases[qids].sum())
        selected = _oracle_ids(ref, ids, generator, target)
        np.testing.assert_array_equal(matrix[i], dense_coverage(ref, selected))
        assert int(draws[i]['target_bases']) == target
        assert abs(int(draws[i]['actual_bases'])-target) <= 15
        assert draws[i]['sampling_status'] != 'FULL_REFERENCE'
        assert draws[i]['selected_ids_sha256'] == hashlib.sha256(ref.source_unit_ids[selected].astype('<i8').tobytes()).hexdigest()
    for name in ('query_windows.npy', 'reference_windows.npy', 'statistics.json', 'decision_methods.tsv', 'sensitivity.tsv'):
        assert (outputs[0]/name).read_bytes() == (outputs[1]/name).read_bytes()
    assert summary['valid_draws'] == 10


@pytest.mark.parametrize('arm', ['low', 'high'])
def test_default_full_and_unaffected_low_are_exact(tmp_path, arm):
    spec = high_fixture(tmp_path)
    spec['arm'] = arm
    implicit = copy.deepcopy(spec)
    implicit['config'].pop('high_depth_mode')
    implicit['config'].pop('high_target_depth')
    explicit = copy.deepcopy(implicit)
    explicit['config']['high_depth_mode'] = 'full'
    variants = [implicit, explicit] + ([spec] if arm == 'low' else [])
    outputs = []
    for i, variant in enumerate(variants):
        output = tmp_path/f'variant-{i}'
        output.mkdir()
        summary = calculate(variant, output)
        assert summary['actual_query_depth'] == 9
        assert 'query_sampling' not in summary
        outputs.append(output)
    for name in ('query_windows.npy', 'reference_windows.npy', 'reference_covered_bases.npy',
                 'statistics.json', 'decision_methods.tsv', 'sensitivity.tsv'):
        assert all((p/name).read_bytes() == (outputs[0]/name).read_bytes() for p in outputs)


@pytest.mark.parametrize('mode,target', [('bad', 5), ('matched', None), ('matched', 0),
    ('matched', -1), ('matched', float('nan')), ('matched', float('inf')), ('full', 5)])
def test_invalid_high_options_fail_before_io(mode, target, tmp_path):
    with pytest.raises(ValueError, match='high_'):
        plan(SimpleNamespace(high_depth_mode=mode, high_target_depth=target))
    assert not list(tmp_path.iterdir())


def test_query_capacity_is_unscored_and_not_upsampled(tmp_path):
    spec = high_fixture(tmp_path)
    spec['config']['high_target_depth'] = 10  # Actual eligible query depth is 9x.
    saved = tmp_path/'spec.json'
    saved.write_text(json.dumps(spec))
    output = tmp_path/'insufficient'
    assert score(SimpleNamespace(spec=saved, output=output, stub=False)) == 0
    summary = json.loads((output/'summary.json').read_text())
    assert summary['status'] == 'INSUFFICIENT_QUERY_DEPTH'
    assert summary['detection_status'] == 'NOT_EVALUATED'
    assert summary['actual_query_depth'] == 9
    assert all(r['detection_status'] == 'NOT_EVALUATED' for r in read_rows(output/'decision_methods.tsv'))
    assert not (output/'reference_windows.npy').exists()


@pytest.mark.parametrize('policy', ['unscored', 'replace'])
def test_actual_reference_capacity_shortage_is_explicit(tmp_path, policy):
    spec = high_fixture(tmp_path)
    source = spec['references'][0]['CramFilePath']
    _source(source, hashlib.md5(b'A'*400).hexdigest(), 20)
    spec['stamps'][source] = stamp(source)
    spec['config']['insufficient_reference_policy'] = policy
    output = tmp_path/'short-reference'
    output.mkdir()
    summary = calculate(spec, output)
    assert summary['detection_status'] == 'NOT_EVALUATED'
    assert summary['status'] == ('INSUFFICIENT_REFERENCE_CAPACITY' if policy == 'replace' else 'COMPLETE_WITH_GAPS')


def test_matched_replacement_uses_healthy_source_and_keeps_all_slots(tmp_path):
    spec = high_fixture(tmp_path)
    original = spec['references'][0]
    healthy_path = tmp_path/'healthy.bam'
    shutil.copyfile(original['CramFilePath'], healthy_path)
    healthy = dict(original, id=2, Sample='healthy', CramFilePath=str(healthy_path))
    spec['references'].append(healthy)
    _source(original['CramFilePath'], hashlib.md5(b'A'*400).hexdigest(), 20)
    spec['stamps'][original['CramFilePath']] = stamp(original['CramFilePath'])
    spec['stamps'][str(healthy_path)] = stamp(healthy_path)
    spec['config']['insufficient_reference_policy'] = 'replace'
    output = tmp_path/'replaced'
    output.mkdir()
    summary = calculate(spec, output)
    assert summary['replaced_draws'] == 10 and summary['valid_draws'] == 10
    draws = read_rows(output/'draws.tsv.gz')
    assert {r['reference_id'] for r in draws} == {'2'}
    assert {r['original_reference_id'] for r in draws} == {'1'}


def test_planner_keeps_source_rng_and_independent_branch_threshold(tmp_path):
    spec = high_fixture(tmp_path)
    manifest = tmp_path/'queries.tsv'
    manifest.write_text('Sample\tGCFID\tDepth\tCramPath\nquery\tGCF_1.1\t10\t'+spec['query']['CramPath']+'\n')
    def planned(name, mode, target, threshold=5):
        opts = SimpleNamespace(**spec['config'], manifest=manifest, index=tmp_path/'reference.sqlite',
            output=tmp_path/name, fai_map=None, fai_dir=None)
        opts.high_depth_mode, opts.high_target_depth, opts.depth_threshold = mode, target, threshold
        plan(opts)
        row, = read_rows(opts.output/'tasks.tsv')
        return json.loads(base64.b64decode(row['payload']))
    full = planned('full-plan', 'full', None)
    matched = planned('matched-plan', 'matched', 3)
    threshold = planned('threshold-plan', 'matched', 3, 7)
    assert full['choices'] == matched['choices'] == threshold['choices']
    assert full['source_rng_sha256'] == matched['source_rng_sha256']
    assert matched['arm'] == threshold['arm'] == 'high'
    assert matched['config']['high_target_depth'] == 3


def test_compact_keeps_sampling_evidence_and_refuses_changed_target(tmp_path):
    from bin import raw_query_chunk as chunk
    from bin.compact_query_results import load
    from test_raw_query_chunk import options
    spec = high_fixture(tmp_path)
    opts = options(tmp_path, [spec])
    opts.result_storage = 'compact'
    assert chunk.run(opts) == 0
    destination = opts.results_root/spec['query_id']
    result = load(destination)
    assert result['result']['high_target_depth'] == 5
    assert result['result']['query_sampling']['target_bases'] == 2000
    assert result['result']['input_query_depth'] == 9
    assert list(p.name for p in destination.iterdir()) == ['result.json.gz']
    spec['config']['high_target_depth'] = 4
    opts = options(tmp_path, [spec], name='changed-target.tsv')
    opts.result_storage = 'compact'
    with pytest.raises(ValueError, match='parameters/code changed|identity changed'):
        chunk.run(opts)


@pytest.mark.skipif(not os.environ.get('COVERAGEMAP_TEST_RUST_LIB'), reason='Set compiled Rust library for engine parity')
@pytest.mark.parametrize('unit', ['read', 'fragment'])
def test_matched_rust_selected_ids_scores_and_decisions(tmp_path, unit):
    from test_native_query_engine import configuration
    from bin.raw_reference_geometry import plan as refplan, build, seal, contract, ReferenceBundle
    spec = high_fixture(tmp_path, unit)
    root, planned = tmp_path/'sealed', tmp_path/'refplan'
    c = contract(unit, 0, 'primary_only', 'strict', 5)
    refplan(tmp_path/'reference.sqlite', planned, root, c)
    receipts = []
    for i, job in enumerate(planned.glob('group-*.json')):
        receipt = tmp_path/f'group-{i}.json'
        build(job, root, receipt)
        receipts.append(receipt)
    seal(planned/'manifest.json', root, receipts, tmp_path/'sealed.json')
    bundle = ReferenceBundle(root, tmp_path/'reference.sqlite', c)
    native_spec = copy.deepcopy(spec)
    native_spec['config'].update(configuration(os.environ.get('COVERAGEMAP_TEST_BLAS_LIB'), 1),
                                 reference_geometry_identity=bundle.sha)
    bundle.attach(native_spec)
    baseline, actual = tmp_path/'baseline', tmp_path/'native'
    baseline.mkdir()
    actual.mkdir()
    expected = calculate(spec, baseline)
    observed = calculate(native_spec, actual)
    assert observed['query_sampling'] == expected['query_sampling']
    assert observed['decoded_reference_files'] == 0
    for name in ('draw_id', 'reference_id', 'rng_sha256', 'selected_ids_sha256', 'status',
                 'intersection', 'union', 'jaccard', 'mate_side', 'actual_bases', 'target_bases'):
        assert [r[name] for r in read_rows(actual/'draws.tsv.gz')] == [r[name] for r in read_rows(baseline/'draws.tsv.gz')]
    for a, b in zip(read_rows(actual/'draws.tsv.gz'), read_rows(baseline/'draws.tsv.gz'), strict=True):
        assert float(a['pearson']) == pytest.approx(float(b['pearson']), abs=1e-12, rel=0)
    for key in ('status', 'detection_status', 'jaccard_decision', 'pearson_decision'):
        assert observed[key] == expected[key]
    for a, b in zip(read_rows(actual/'decision_methods.tsv'), read_rows(baseline/'decision_methods.tsv'), strict=True):
        for key in ('method', 'jaccard_decision', 'pearson_decision', 'detection_status'):
            assert a[key] == b[key]


@pytest.mark.skipif(not os.environ.get('COVERAGEMAP_TEST_NEXTFLOW'), reason='Set official Nextflow for native workflow acceptance')
def test_native_nextflow_matched_forwarding_resume_and_stub(tmp_path):
    import gzip
    import subprocess
    import sys
    from bin.compact_query_results import load
    spec = high_fixture(tmp_path)
    manifest = tmp_path/'queries.tsv'
    manifest.write_text('Sample\tGCFID\tDepth\tCramPath\nquery\tGCF_1.1\t10\t'+spec['query']['CramPath']+'\n')
    scratch = tmp_path/'scratch'
    scratch.mkdir()
    override = tmp_path/'local.config'
    override.write_text('conda.enabled=false\n'+f"env.PATH='{Path(sys.executable).parent}:'+System.getenv('PATH')\n")
    root = Path(__file__).resolve().parents[1]
    command = [os.environ['COVERAGEMAP_TEST_NEXTFLOW'], '-C', f'{root}/raw_query/nextflow.config,{override}',
        'run', str(root/'raw_query/main.nf'), '-profile', 'local', '-work-dir', str(tmp_path/'work'),
        '--outdir', str(tmp_path/'results'), '--manifest', str(manifest), '--index', str(tmp_path/'reference.sqlite'),
        '--query_engine', 'python', '--alpha', '.05', '--window_size', '1', '--reference_draws', '10',
        '--min_samples', '0', '--query_cpus', '1', '--query_tmp_dir', str(scratch),
        '--high_depth_mode', 'matched', '--high_target_depth', '5', '--sampling_tolerance_bp', '15']
    environment = dict(os.environ, NXF_SYNTAX_PARSER='v2', PYTHONDONTWRITEBYTECODE='1')
    for run in range(2):
        trace = tmp_path/f'trace-{run}.tsv'
        args = command+['-with-trace', str(trace)]+(['-resume'] if run else [])
        completed = subprocess.run(args, cwd=tmp_path, env=environment, text=True, capture_output=True, timeout=180)
        (tmp_path/f'command-{run}.json').write_text(json.dumps(args, indent=2))
        (tmp_path/f'console-{run}.log').write_text(completed.stdout+completed.stderr)
        assert completed.returncode == 0, completed.stdout+completed.stderr
        tasks = [r for r in read_rows(trace) if 'RAW_QUERY_CHUNK (' in r['name']]
        assert len(tasks) == 1 and tasks[0]['status'] == ('CACHED' if run else 'COMPLETED')
        assert not list(scratch.iterdir())
        result = load(tmp_path/'results/queries/q00000001')
        summary = result['result']
        assert summary['arm'] == 'high' and summary['high_depth_mode'] == 'matched'
        assert summary['query_sampling']['target_bases'] == 2000
        assert summary['actual_query_depth'] == 5.025
        with gzip.open(tmp_path/'results/run_parameters.json.gz', 'rt') as handle:
            config = json.load(handle)['config']
        assert config['high_depth_mode'] == 'matched' and config['high_target_depth'] == 5
    stub = command.copy()
    stub[stub.index('--outdir')+1] = str(tmp_path/'stub-results')
    stub[stub.index('-work-dir')+1] = str(tmp_path/'stub-work')
    completed = subprocess.run(stub+['-stub-run'], cwd=tmp_path, env=environment,
                               text=True, capture_output=True, timeout=180)
    (tmp_path/'stub.log').write_text(completed.stdout+completed.stderr)
    assert completed.returncode == 0, completed.stdout+completed.stderr
    assert load(tmp_path/'stub-results/queries/q00000001')['result']['status'] == 'STUB'
