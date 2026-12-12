"""Synthetic exact truth and frozen raw-query parity for the Rust candidate.

Set COVERAGEMAP_TEST_RUST_LIB to the release library. No production data.
The optional COVERAGEMAP_TEST_BLAS_LIB additionally exercises the tiled BLAS backend.
"""
import copy
import json
import os
from pathlib import Path

import numpy as np
import pytest

from bin.coverage_core import BlockPool, window_sums, covered_sums
from bin.native_query_engine import NativeScorer, NativeError, admit
from bin.query_manifest_stats import similarity, reference_row_means
from bin.raw_cram_query import calculate
from bin.raw_query_outputs import read_rows
from bin.raw_reference_geometry import plan, build, seal, contract, ReferenceBundle
from test_raw_query_vnext import _fixture

LIB = os.environ.get('COVERAGEMAP_TEST_RUST_LIB')
BLAS = os.environ.get('COVERAGEMAP_TEST_BLAS_LIB')
pytestmark = pytest.mark.skipif(not LIB, reason='Set COVERAGEMAP_TEST_RUST_LIB to the compiled release library')


def configuration(blas, threads, **extra):
    return dict(query_engine='rust', threads=threads, result_storage='compact',
                jaccard_coverage_threshold=0., jaccard_coverage_thresholds='default',
                **admit(LIB, blas, 256, 256, threads), **extra)


@pytest.mark.parametrize('threads',[1,2])
@pytest.mark.parametrize('window',[1,7,101])
@pytest.mark.parametrize('backend',['scalar','blas'])
def test_exact_geometry_and_weighted_null(tmp_path, threads, window, backend):
    if backend=='blas' and not BLAS:
        pytest.skip('Set COVERAGEMAP_TEST_BLAS_LIB for BLAS gate')
    edges=np.array([*range(0,103,window),103],dtype=np.int64)
    pool=BlockPool.from_intervals(np.array([[0,11],[5,19],[21,45],[40,67],[67,103],
                                            [1,8],[94,103],[18,40]]),103)
    selections=[np.array(x) for x in ([0,1,2,3],[3,4,5],[1,4,6],[0,7],[0,1,2,3])]
    config=configuration(BLAS if backend=='blas' else None,threads)
    # Last slot intentionally repeats a profile. Native identity reuse must retain its weight.
    with NativeScorer(edges,config,8,tmp_path) as native:
        ids=[native.add(pool,s) for s in selections[:-1]]
        ids.append(ids[0])
        native.finish(True)
        matrix=np.array([window_sums(pool,s,edges) for s in selections])
        breadth=np.array([covered_sums(pool,edges,s) for s in selections])
        for t,tau in enumerate(native.grid):
            for i in range(len(ids)):
                for j in range(len(ids)):
                    expected=similarity(matrix[i],matrix[j],covered_x=breadth[i],
                                        covered_y=breadth[j],lengths=np.diff(edges),threshold=tau)
                    actual=native.pair(ids[i],ids[j],t)
                    for key in ('intersection','union','jaccard','jaccard_status','pearson_status'):
                        assert actual[key]==expected[key]
                    if expected['pearson'] is None:
                        assert actual['pearson'] is None
                    else:
                        assert actual['pearson']==pytest.approx(expected['pearson'],abs=1e-12,rel=0)
            expected=reference_row_means(matrix,1,covered=breadth,lengths=np.diff(edges),threshold=tau)
            actual=native.nulls(ids,t)
            assert actual['jaccard']==expected['jaccard']
            for x,y in zip(actual['pearson'],expected['pearson']):
                assert x==pytest.approx(y,abs=1e-12,rel=0) if y is not None else x is None


@pytest.mark.parametrize('arm',['low','high'])
@pytest.mark.parametrize('unit',['read','fragment'])
def test_raw_scoring_reference_reuse_and_selected_ids(tmp_path,arm,unit):
    spec,_=_fixture(tmp_path)
    spec['arm']=arm
    spec['config'].update(sampling_unit=unit,result_storage='compact',
                          jaccard_methods='normal,empirical,minimum,bootstrap',
                          bootstrap_replicates=100,jaccard_coverage_thresholds='default')
    root=tmp_path/'sealed'
    config=spec['config']
    c=contract(unit,config['min_mapq'],config['coverage_alignment_policy'],'strict',5)
    planned=tmp_path/'refplan'
    plan(tmp_path/'reference.sqlite',planned,root,c)
    receipts=[]
    for i,job in enumerate(planned.glob('group-*.json')):
        receipt=tmp_path/f'group-{i}.json'
        build(job,root,receipt)
        receipts.append(receipt)
    seal(planned/'manifest.json',root,receipts,tmp_path/'sealed.json')
    bundle=ReferenceBundle(root,tmp_path/'reference.sqlite',c)
    native_spec=copy.deepcopy(spec)
    native_spec['config'].update(configuration(BLAS,1),reference_geometry_identity=bundle.sha)
    bundle.attach(native_spec)
    expected_dir=tmp_path/'baseline'; expected_dir.mkdir()
    actual_dir=tmp_path/'native'; actual_dir.mkdir()
    expected=calculate(spec,expected_dir)
    seen=[]
    from bin.raw_cram_pool import extract_once
    def extractor(path,*args,**kwargs):
        seen.append(str(path))
        assert str(path)==spec['query']['CramPath'], 'Query must never decode reference CRAM'
        return extract_once(path,*args,**kwargs)
    actual=calculate(native_spec,actual_dir,extractor=extractor)
    assert len(seen)==1
    assert actual['decoded_reference_files']==0
    for key in ('valid_draws','requested_draws','actual_query_depth','actual_query_coverage','jaccard'):
        assert actual[key]==expected[key]
    for a,b in zip(read_rows(actual_dir/'draws.tsv.gz'),read_rows(expected_dir/'draws.tsv.gz'),strict=True):
        for key in ('draw_id','reference_id','original_reference_id','rng_sha256','selected_ids_sha256',
                    'status','intersection','union','jaccard','mate_side','actual_bases','sampling_status'):
            assert a[key]==b[key],key
        assert float(a['pearson'])==pytest.approx(float(b['pearson']),abs=1e-12,rel=0) if b['pearson'] else not a['pearson']
    # Degenerate nulls require explicit review; never hide a decision change in a tolerance.
    for key in ('status','detection_status','jaccard_decision','pearson_decision'):
        assert actual[key]==expected[key], (key,actual,expected)
    for a,b in zip(read_rows(actual_dir/'decision_methods.tsv'),read_rows(expected_dir/'decision_methods.tsv'),strict=True):
        for key in ('method','jaccard_decision','pearson_decision','detection_status'):
            assert a[key]==b[key],key


def test_workspace_admission(tmp_path):
    config=configuration(None,1)
    config['native_memory_mib']=1
    with pytest.raises(NativeError,match='workspace budget'):
        NativeScorer(np.arange(101,dtype=np.int64),config,10,tmp_path)
