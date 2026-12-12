"""Lossless evidence roundtrips, coordinate identity and downstream equivalence."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import gzip
import json
from pathlib import Path
import shutil
from types import SimpleNamespace

import numpy as np
import pytest

from bin import result_storage as storage
from bin.raw_cram_query import calculate
from bin.query_decision_methods import evaluate_saved
from bin.diagnostics.query_similarity_plot import coverage_data
from bin.query_manifest_stats import similarity, low_null
from test_raw_query_vnext import _fixture


def coordinates(tmp_path, name, *, size=1, gcf='GCF_1.1', missing=None):
    directory = tmp_path / name
    directory.mkdir()
    np.save(directory/'edges.npy', np.arange(0, 9, size, dtype=np.int64))
    np.save(directory/'window_lengths.npy', np.full(8//size, size, dtype=np.int64))
    (directory/'windows.tsv').write_text('bin\tstart\n' + ''.join(
        f'{i}\t{j}\n' for i,j in enumerate(range(0,8,size))))
    (directory/'layout.json').write_text(json.dumps(dict(
        names=['chr1'], lengths=[8], md5=['abc'], missing_query_header_contigs=missing or [])))
    return directory, dict(query=dict(GCFID=gcf), config=dict(window_size=size, bin_count=None))


def publish(tmp_path, source, spec, qid, *, successful=True):
    destination = tmp_path/'run/queries'/qid
    storage.compact_result(source, destination, tmp_path/'run/coordinates', spec,
                           successful=successful)
    shutil.copytree(source, destination)
    return destination


@pytest.mark.parametrize('values', [
    np.array([np.iinfo(np.int64).min, -1, 0, np.iinfo(np.int64).max], dtype='>i8'),
    np.empty((0, 4), dtype=np.int64), np.arange(24,dtype=np.int64).reshape(2,3,4),
])
def test_whole_npy_byte_and_dtype_roundtrip(tmp_path, values):
    source = tmp_path/'private'
    source.mkdir()
    np.save(source/'query_windows.npy', values)
    original = (source/'query_windows.npy').read_bytes()
    destination = publish(tmp_path, source, {}, 'q00000001', successful=False)
    scratch = tmp_path/'scratch'
    scratch.mkdir()
    with storage.open_array(destination, 'query_windows.npy', scratch_dir=scratch) as array:
        assert array.dtype == values.dtype and array.shape == values.shape
        np.testing.assert_array_equal(array, values)
    assert not list(scratch.iterdir())
    export = tmp_path/'export'
    storage.export_legacy(destination, export)
    assert (export/'query_windows.npy').read_bytes() == original
    with pytest.raises(FileExistsError):
        storage.export_legacy(destination, export)


def test_shared_coordinate_pool_query_evidence_and_portability(tmp_path):
    a, spec = coordinates(tmp_path, 'a')
    b, _ = coordinates(tmp_path, 'b', missing=['query-specific-omission'])
    expected = {p.name:p.read_bytes() for p in a.iterdir()}
    first = publish(tmp_path, a, spec, 'q00000001')
    second = publish(tmp_path, b, spec, 'q00000002')
    pool = tmp_path/'run/coordinates'
    assert len(list(pool.iterdir())) == 1
    assert not (first/'edges.npy.gz').exists()
    assert json.loads(storage.read_text(second/'layout.json'))['missing_query_header_contigs']
    # A Nextflow directory symlink must resolve before following the relative pool locator.
    staged = tmp_path/'staged'
    staged.symlink_to(first, target_is_directory=True)
    with storage.open_array(staged, 'edges.npy') as array:
        np.testing.assert_array_equal(array,np.arange(9))
    moved = tmp_path/'moved'
    shutil.move(tmp_path/'run', moved)
    storage.export_legacy(moved/'queries/q00000001', tmp_path/'export')
    for name, data in expected.items():
        assert (tmp_path/'export'/name).read_bytes() == data


def test_different_coordinate_parameters_and_gcf_never_share(tmp_path):
    for i, (size, gcf) in enumerate([(1,'GCF_1.1'), (2,'GCF_1.1'), (1,'GCF_2.1')]):
        source, spec = coordinates(tmp_path, str(i), size=size, gcf=gcf)
        publish(tmp_path, source, spec, f'q{i:08d}')
    assert len(list((tmp_path/'run/coordinates').iterdir())) == 3


def test_atomic_coordinate_race_and_incomplete_pool_rejected(tmp_path):
    first, spec = coordinates(tmp_path, 'first')
    second, _ = coordinates(tmp_path, 'second')
    with ThreadPoolExecutor(max_workers=2) as executor:
        results = list(executor.map(lambda item: publish(tmp_path,item[0],spec,item[1]),
                                    [(first,'q00000001'),(second,'q00000002')]))
    pool = tmp_path/'run/coordinates'
    assert len(list(pool.iterdir())) == 1
    for result in results:
        storage.validate_storage(result)
    shared, = pool.iterdir()
    storage.artifact_path(shared/'coordinates.json').unlink()
    third, _ = coordinates(tmp_path, 'third')
    with pytest.raises(ValueError,match='Incomplete shared'):
        publish(tmp_path,third,spec,'q00000003')
    assert (third/'edges.npy').is_file()


def test_failed_partial_coordinates_do_not_poison_shared_pool(tmp_path):
    source, spec = coordinates(tmp_path,'failed')
    (source/'windows.tsv').write_text('incomplete')
    failed = publish(tmp_path,source,spec,'q00000001',successful=False)
    assert not (tmp_path/'run/coordinates').exists()
    assert (failed/'edges.npy.gz').is_file() and (failed/'windows.tsv.gz').is_file()
    good, _ = coordinates(tmp_path,'good')
    publish(tmp_path,good,spec,'q00000002')
    assert len(list((tmp_path/'run/coordinates').iterdir())) == 1


def test_missing_corrupt_and_invalid_locator_fail_without_scratch_leak(tmp_path):
    source, spec = coordinates(tmp_path,'source')
    np.save(source/'query_windows.npy',np.arange(8,dtype=np.int64))
    result = publish(tmp_path,source,spec,'q00000001')
    scratch = tmp_path/'scratch'
    scratch.mkdir()
    path = result/'query_windows.npy.gz'
    path.write_bytes(path.read_bytes()[:-5])
    with pytest.raises((EOFError,OSError)):
        with storage.open_array(result,'query_windows.npy',scratch_dir=scratch):
            pass
    assert not list(scratch.iterdir())
    path.unlink()
    with pytest.raises(FileNotFoundError):
        storage.has_array(result,'query_windows.npy')
    with pytest.raises(FileNotFoundError):
        storage.validate_storage(result)
    saved = json.loads(storage.read_text(result/storage.MANIFEST))
    saved['coordinates']['path'] = '/somewhere/else'
    with gzip.open(storage.artifact_path(result/storage.MANIFEST),'wt') as handle:
        json.dump(saved,handle)
    with pytest.raises(ValueError,match='locator'):
        storage.result_file(result,'edges.npy')


def test_context_exception_closes_mapping_and_preserves_unrelated_scratch(tmp_path):
    source = tmp_path/'private'
    source.mkdir()
    np.save(source/'query_windows.npy',np.arange(8,dtype=np.int64))
    result = publish(tmp_path,source,{},'q00000001',successful=False)
    scratch = tmp_path/'scratch'
    scratch.mkdir()
    sentinel = scratch/'unrelated'
    sentinel.write_text('keep')
    with pytest.raises(RuntimeError):
        with storage.open_array(result,'query_windows.npy',scratch_dir=scratch) as array:
            held = array
            raise RuntimeError('consumer failed')
    assert held._mmap.closed
    assert list(scratch.iterdir()) == [sentinel]


def test_rendered_png_identical_between_legacy_and_lossless(tmp_path):
    pytest.importorskip('matplotlib')
    from bin.diagnostics import query_similarity_plot as plot
    spec, _ = _fixture(tmp_path)
    baseline = tmp_path/'baseline'
    baseline.mkdir()
    row = calculate(spec,baseline)
    private = tmp_path/'private'
    shutil.copytree(baseline,private)
    result = publish(tmp_path,private,spec,'q00000001')
    for label, directory in [('legacy',baseline),('lossless',result)]:
        panels,reasons,_ = plot.plot_data(row,(directory/'null.tsv.gz',None))
        coverage,gaps = plot.coverage_data(row,(directory/'null.tsv.gz',None))
        plot.render(row,panels,reasons+gaps,tmp_path/(label+'.png'),coverage)
    assert (tmp_path/'legacy.png').read_bytes() == (tmp_path/'lossless.png').read_bytes()


@pytest.mark.parametrize('unit', ['read','fragment'])
@pytest.mark.parametrize('arm', ['low','high'])
def test_frozen_science_and_all_evidence_identical_after_compaction(tmp_path, unit, arm):
    spec, _ = _fixture(tmp_path)
    spec['arm'] = arm
    spec['config'].update(sampling_unit=unit,
        jaccard_methods='normal,empirical,minimum,bootstrap',
        jaccard_coverage_thresholds='default')
    baseline = tmp_path/'baseline'
    baseline.mkdir()
    summary = calculate(spec,baseline)
    original = {str(p.relative_to(baseline)):p.read_bytes() for p in baseline.rglob('*') if p.is_file()}
    private = tmp_path/'private'
    shutil.copytree(baseline,private)
    result = publish(tmp_path,private,spec,'q00000001')
    restored = tmp_path/'restored'
    storage.export_legacy(result,restored)
    assert {str(p.relative_to(restored)):p.read_bytes() for p in restored.rglob('*') if p.is_file()} == original
    # Independent frozen-vector calculations use identical restored values.
    with ExitStack() as stack:
        q,r,qb,rb,widths = [stack.enter_context(storage.open_array(result,name)) for name in (
            'query_windows.npy','reference_windows.npy','query_covered_bases.npy',
            'reference_covered_bases.npy','window_lengths.npy')]
        expected = similarity(np.load(baseline/'query_windows.npy'),
            np.load(baseline/'reference_windows.npy')[0],
            covered_x=np.load(baseline/'query_covered_bases.npy'),
            covered_y=np.load(baseline/'reference_covered_bases.npy')[0],
            lengths=np.load(baseline/'window_lengths.npy'))
        assert similarity(q,r[0],covered_x=qb,covered_y=rb[0],lengths=widths) == expected
        actual_nulls = low_null(r,covered=rb,lengths=widths)
        expected_nulls = low_null(np.load(baseline/'reference_windows.npy'),
            covered=np.load(baseline/'reference_covered_bases.npy'),lengths=np.load(baseline/'window_lengths.npy'))
        assert actual_nulls == expected_nulls
    methods = dict(methods=spec['config']['jaccard_methods'],bootstrap_replicates=100)
    assert evaluate_saved(result,summary,**methods) == evaluate_saved(baseline,summary,**methods)
    assert coverage_data(summary,(result/'null.tsv.gz',None)) == coverage_data(
        summary,(baseline/'null.tsv.gz',None))
