"""Exact compatibility checks for reference geometry loading and sampling."""
import numpy as np
import pytest

from bin.coverage_core import BlockPool, Reference
from bin.raw_geometry_cache import EXTRA, _read_cache, _write_cache, _source_ids_unique
from bin.raw_query_sampling import (compatible_reference_ids, prepare_reference_units,
                                    select_nearest_units, select_prepared_units)


@pytest.mark.parametrize('dtype', [np.int32, np.int64, np.uint32, np.uint64])
@pytest.mark.parametrize('ids', [[], [2], [1, 4, 9], [9, 1, 4], [1, 4, 4], [9, 1, 9]])
def test_source_id_uniqueness(dtype, ids):
    values = np.asarray(ids, dtype=dtype)
    assert _source_ids_unique(values) == (np.unique(values).size == values.size)


@pytest.mark.parametrize('ids,valid', [([1, 4, 9], True), ([9, 1, 4], True),
                                      ([1, 4, 4], False), ([-1, 4, 9], False)])
def test_archive_read_contract(tmp_path, ids, valid):
    ref = Reference(('chr1',), (100,), ('a' * 32,))
    pool = BlockPool.from_intervals([(1, 5), (10, 15), (30, 40)], 100)
    pool.source_unit_ids = np.asarray(ids, dtype=np.int64)
    pool.unit_read_counts = np.ones(3, dtype=np.int64)
    pool.unit_segment_counts = np.ones(3, dtype=np.int64)
    pool.unit_fragment_ids = np.arange(3, dtype=np.int64)
    pool.unit_mate_sides = np.array([1, 2, 0], dtype=np.uint8)
    pool.sampling_unit = 'read'
    path = tmp_path / 'geometry.npz'
    _write_cache(path, pool, ref, [])
    if not valid:
        with pytest.raises(ValueError, match='Invalid cached unit metadata'):
            _read_cache(path, ref)
        return
    loaded, layout, missing = _read_cache(path, ref)
    path.unlink()  # arrays must not depend on the closed archive
    assert layout == ref and not missing
    for name in ('starts', 'ends', 'indptr', 'unit_bases', *EXTRA):
        np.testing.assert_array_equal(getattr(loaded, name), getattr(pool, name))
        assert getattr(loaded, name).dtype == getattr(pool, name).dtype
        assert getattr(loaded, name).flags.writeable == (name in EXTRA)
    assert loaded.total_bases == pool.total_bases


def test_prepared_sampling_exact_legacy():
    # Include a block boundary, mate filtering, ties, empty/oversize target.
    n = 140000
    pool = BlockPool.from_intervals(np.column_stack((np.zeros(n, dtype=np.int64),
                                                  np.arange(n, dtype=np.int64) % 7 + 1)), 8)
    pool.unit_mate_sides = np.arange(n, dtype=np.uint8) % 2 + 1
    for side in ('all', 'read1', 'read2'):
        ids = compatible_reference_ids(pool, side)
        prepared = prepare_reference_units(pool, side)
        for target in (0, 1, 9, 262144, 1000000):
            for seed in (1, 401):
                old = np.random.default_rng(seed)
                new = np.random.default_rng(seed)
                if target:
                    order = old.permutation(ids)
                    running = np.cumsum(pool.unit_bases[order], dtype=np.int64)
                    at = int(np.searchsorted(running, target, side='left'))
                    best = min(len(ids), at + 1)
                    if at > 0:
                        before = int(running[at - 1])
                        after = int(running[at]) if at < len(ids) else before
                        if abs(before - target) <= abs(after - target):
                            best = at
                    expected = order[:best]
                    actual = int(running[best-1])
                    available = int(pool.unit_bases[ids].sum(dtype=np.int64))
                    delta = actual - target
                    status = 'EXACT' if delta == 0 else 'OVERSHOOT' if delta > 0 else 'UNDERSHOOT'
                    fields = (actual, target, available, delta, abs(delta) <= 150, status)
                else:
                    expected = ids[:0]
                    fields = (0, 0, 0, 0, False, 'NO_ELIGIBLE_UNITS')
                got = select_prepared_units(pool, prepared, new, target, 150)
                np.testing.assert_array_equal(got.indices, expected)
                assert (got.actual_bases, got.target_bases, got.available_bases,
                        got.delta_bases, got.within_tolerance, got.sampling_status) == fields
                assert old.bit_generator.state == new.bit_generator.state
                direct_rng = np.random.default_rng(seed)
                direct = select_nearest_units(pool, ids, direct_rng, target, 150)
                np.testing.assert_array_equal(direct.indices, expected)
                assert direct_rng.bit_generator.state == old.bit_generator.state
