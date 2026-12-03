"""Exact reference sampler V2: NPZ, PCG64 state, evidence and profiles."""
import hashlib
import os
import numpy as np
import pytest

from bin.coverage_core import BlockPool, Reference
from bin.native_query_engine import NativeScorer, NativeError, admit
from bin.raw_geometry_cache import _read_cache, _write_cache, EXTRA
from bin.raw_query_sampling import compatible_reference_ids, select_nearest_units

LIB = os.environ.get("COVERAGEMAP_TEST_RUST_LIB")
BLAS = os.environ.get("COVERAGEMAP_TEST_BLAS_LIB")
pytestmark = pytest.mark.skipif(not LIB, reason="Set COVERAGEMAP_TEST_RUST_LIB to the V2 release library")


def config(threads):
    return dict(threads=threads, jaccard_coverage_threshold=0.,
                jaccard_coverage_thresholds="default", query_engine="rust",
                result_storage="compact", **admit(LIB, BLAS, 256, 256, threads))


def fixture(dtype=np.int64, n=307):
    starts = np.arange(n, dtype=np.int64) * 3 % 57
    ends = starts + np.arange(n, dtype=np.int64) % 7 + 1
    pool = BlockPool(starts.astype(dtype), ends.astype(dtype),
                     np.arange(n+1, dtype=dtype), 64)
    pool.source_unit_ids = (np.arange(n, dtype=np.int64)[::-1] * 3 + 2).astype(dtype)
    pool.unit_read_counts = np.arange(n, dtype=np.int64) % 2 + 1
    pool.unit_segment_counts = pool.unit_read_counts + 1
    pool.unit_fragment_ids = np.arange(n, dtype=np.int64) // 2
    pool.unit_mate_sides = (np.arange(n) % 3).astype(np.int8)
    pool.sampling_unit = "read"
    ref = Reference(("chr1",), (64,), ("a"*32,))
    return pool, ref


@pytest.mark.parametrize("threads", [1, 2, 4])
@pytest.mark.parametrize("window", [1, 7])
@pytest.mark.parametrize("dtype", [np.int64, np.uint32, np.uint64])
def test_native_draws_and_profiles(tmp_path, threads, window, dtype):
    pool, ref = fixture(dtype)
    archive = tmp_path / "existing.npz"
    _write_cache(archive, pool, ref, [])
    edges = np.array([*range(0, 64, window), 64], dtype=np.int64)
    cases = [(side, target, seed) for side in ("all", "read1", "read2", "both")
             for target in (0, 1, 27, 28, 32, 127, 5000)
             for seed in (401, 17, 99)]
    with NativeScorer(edges, config(threads), 2*len(cases)+3, tmp_path) as native:
        loaded, observed, missing = _read_cache(archive, ref, pool_factory=native.geometry_pool)
        assert observed == ref and not missing
        assert loaded.total_bases == pool.total_bases
        for name in ("starts", "ends", "indptr", "unit_bases", *EXTRA):
            np.testing.assert_array_equal(getattr(loaded, name), getattr(pool, name))
        jobs, expected = [], []
        for number, (side, target, seed) in enumerate(cases):
            token = np.array([seed, 17, 22, 401], dtype="<u4")
            a, b = np.random.default_rng(token), np.random.default_rng(token)
            ids = compatible_reference_ids(pool, side)
            draw = select_nearest_units(pool, ids, a, target, 3)
            jobs.append((number, side, target, 3, b))
            expected.append((draw, a))
        actual = list(native.sample_reference(loaded, jobs))
        assert [number for number, _ in actual] == list(range(len(cases)))
        native_ids, oracle_ids = [], []
        for number, evidence in actual:
            draw, generator = expected[number]
            ids = draw.indices
            assert jobs[number][4].bit_generator.state == generator.bit_generator.state
            assert evidence.units == len(ids)
            assert evidence.actual == draw.actual_bases
            assert evidence.available == draw.available_bases
            if not len(ids):
                assert evidence.profile == np.iinfo(np.uint64).max
                continue
            assert bytes(evidence.sha256).hex() == hashlib.sha256(
                pool.source_unit_ids[ids].astype("<i8").tobytes()).hexdigest()
            assert evidence.reads == pool.unit_read_counts[ids].sum()
            assert evidence.segments == pool.unit_segment_counts[ids].sum()
            assert evidence.fragments == len(np.unique(pool.unit_fragment_ids[ids]))
            assert evidence.blocks == (pool.indptr[ids+1] - pool.indptr[ids]).sum()
            native_ids.append(int(evidence.profile))
            oracle_ids.append(native.add(pool, ids))
            assert native.stats(native_ids[-1]) == native.stats(oracle_ids[-1])
        native.finish(True)
        for a, b in zip(native_ids, oracle_ids, strict=True):
            assert native.pair(a, a) == native.pair(a, b)
        got, want = native.nulls(native_ids), None
        # Null cache is keyed by threshold and expects one frozen slot axis.
        # Pairwise comparison also checks cross-draw profiles without reusing it.
        for i in range(0, len(native_ids), 7):
            for j in range(0, len(native_ids), 11):
                assert native.pair(native_ids[i], native_ids[j]) == native.pair(oracle_ids[i], oracle_ids[j])
        assert len(got["jaccard"]) == len(native_ids)


@pytest.mark.parametrize("field,value", [
    ("source_unit_ids", -1), ("source_unit_ids", 2),
    ("unit_fragment_ids", -1), ("unit_mate_sides", 3),
    ("unit_read_counts", 0), ("unit_segment_counts", 0)])
def test_native_invalid_geometry(tmp_path, field, value):
    pool, ref = fixture()
    getattr(pool, field)[0] = value
    archive = tmp_path/"invalid.npz"
    _write_cache(archive, pool, ref, [])
    with NativeScorer(np.arange(65), config(1), 4, tmp_path) as native:
        with pytest.raises(NativeError):
            _read_cache(archive, ref, pool_factory=native.geometry_pool)


def test_empty_candidate_and_zero_copy(tmp_path):
    pool, ref = fixture(n=5)
    pool.unit_mate_sides[:] = 1
    with NativeScorer(np.arange(65), config(2), 4, tmp_path) as native:
        loaded = native.geometry_pool((pool.starts,pool.ends,pool.indptr),
                                      {name:getattr(pool,name) for name in EXTRA},ref.length)
        assert all(np.shares_memory(getattr(loaded,name), value)
                   for name,value in zip(("starts","ends","indptr"),loaded._native_geometry))
        rng=np.random.default_rng(401)
        before=rng.bit_generator.state
        [(_, evidence)]=list(native.sample_reference(loaded, [(0,"read2",25,3,rng)]))
        assert not evidence.units and not evidence.available and not evidence.actual
        assert rng.bit_generator.state == before
