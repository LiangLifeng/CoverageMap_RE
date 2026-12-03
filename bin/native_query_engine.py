"""Native geometry, reference sampling and scoring; frozen seed/source selection."""
import ctypes as C
import hashlib
import math
import os
from pathlib import Path
import shutil
import tempfile

import numpy as np

from bin.jaccard_breadth import thresholds
from bin.native_reference_sampler import bind_sampling, NativeReferencePool, sample_batches, u64_geometry

U64 = C.POINTER(C.c_uint64)
F64 = C.POINTER(C.c_double)
SIZE = C.c_size_t
HANDLE = C.c_void_p
MIB = 1024 * 1024


class NativeError(RuntimeError):
    """Infrastructure/backend error, never interpreted as bad reference support."""


class Score(C.Structure):
    _fields_ = [('intersection', C.c_uint64), ('union', C.c_uint64), ('pearson', C.c_double)]


def identity(path):
    path = Path(path).resolve(strict=True)
    if not path.is_file():
        raise ValueError(f'Native library must be a file: {path}')
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(MIB), b''):
            digest.update(block)
    st = path.stat()
    return dict(path=str(path), sha256=digest.hexdigest(), size=st.st_size, mtime_ns=st.st_mtime_ns)


def check_identity(record, *, full=False):
    st = Path(record['path']).stat()
    if st.st_size != record['size'] or st.st_mtime_ns != record['mtime_ns']:
        raise NativeError(f"Native library changed after planning: {record['path']}")
    if full and identity(record['path']) != record:
        raise NativeError(f"Native library content changed: {record['path']}")


def _load(path):
    lib = C.CDLL(str(path))
    signatures = {
        'cm_abi': (C.c_uint32, []),
        'cm_error': (C.c_char_p, []),
        'cm_probe': (C.c_int, [C.c_char_p, SIZE]),
        'cm_new': (HANDLE, [U64, SIZE, F64, SIZE, SIZE, SIZE, SIZE, SIZE, C.c_char_p, C.c_char_p]),
        'cm_free': (None, [HANDLE]),
        'cm_add': (C.c_int, [HANDLE, U64, U64, SIZE, U64, SIZE, U64, SIZE, U64]),
        'cm_stats': (C.c_int, [HANDLE, SIZE, SIZE, U64]),
        'cm_finish': (C.c_int, [HANDLE, C.c_int]),
        'cm_pair': (C.c_int, [HANDLE, SIZE, SIZE, SIZE, C.POINTER(Score)]),
        'cm_null': (C.c_int, [HANDLE, U64, SIZE, SIZE, F64, F64]),
        'cm_spool_bytes': (C.c_uint64, [HANDLE]),
    }
    for name, (restype, argtypes) in signatures.items():
        fn = getattr(lib, name)
        fn.restype, fn.argtypes = restype, argtypes
    if lib.cm_abi() != 1:
        raise NativeError('Unsupported native scorer ABI')
    try:
        bind_sampling(lib)
    except (AttributeError, ValueError) as exc:
        raise NativeError("Rebuild the Rust library with native reference sampling support") from exc
    return lib


def _error(lib):
    return NativeError((lib.cm_error() or b'Unknown native failure').decode(errors='replace'))


def admit(library, blas, memory_mib, scratch_mib, threads):
    if not library or min(memory_mib, scratch_mib, threads) < 1:
        raise ValueError('Rust engine requires --native-library and positive native budgets/threads')
    native = identity(library)
    backend = identity(blas) if blas else None
    lib = _load(native['path'])
    # Load/check ABI before dispatch, not for the first time on a large query.
    if lib.cm_probe(os.fsencode(backend['path']) if backend else b'', 1):
        raise _error(lib)
    return dict(native_library=native, native_blas=backend,
                native_memory_mib=memory_mib, native_scratch_mib=scratch_mib,
                native_numeric_contract='integer-gram-f64-epsilon-v1',
                native_sampling_contract='numpy-pcg64-permutation-prefix-v1')


def _u64(values):
    return np.ascontiguousarray(values, dtype=np.uint64)


def _ptr(values):
    return values.ctypes.data_as(U64)


class NativeScorer:
    def __init__(self, edges, config, capacity, scratch_parent):
        self.config = config
        self.grid = thresholds(config['jaccard_coverage_threshold'], config.get('jaccard_coverage_thresholds'))
        self.unit_windows = int(edges[-1]) == len(edges)-1
        self.temporary = None
        self.handle = None
        self.pair_cache = {}
        self.null_cache = {}
        self.stats_cache = {}
        cpus = int(config['threads'])
        if hasattr(os, 'sched_getaffinity') and len(os.sched_getaffinity(0)) < cpus:
            raise NativeError('Requested native threads exceed process CPU affinity')
        if os.environ.get('SLURM_CPUS_PER_TASK') and cpus > int(os.environ['SLURM_CPUS_PER_TASK']):
            raise NativeError('Requested native threads exceed SLURM_CPUS_PER_TASK')
        for record in (config['native_library'], config.get('native_blas')):
            if record is not None:
                check_identity(record)
        self.lib = _load(config['native_library']['path'])
        self.temporary = tempfile.TemporaryDirectory(prefix='rust-scorer-', dir=os.environ.get('TMPDIR') or scratch_parent)
        try:
            free = shutil.disk_usage(self.temporary.name).free // MIB
            scratch = min(config['native_scratch_mib'], max(0, free-256))
            if scratch < 1:
                raise NativeError('Insufficient query-local scratch space')
            edges = _u64(edges)
            taus = np.ascontiguousarray(self.grid, dtype=np.float64)
            self.handle = self.lib.cm_new(
                _ptr(edges), len(edges), taus.ctypes.data_as(F64), len(taus), capacity,
                config['native_memory_mib'], scratch, config['threads'],
                os.fsencode(Path(self.temporary.name)/'depth.spool'),
                os.fsencode(config['native_blas']['path']) if config.get('native_blas') else b'')
            if not self.handle:
                raise _error(self.lib)
        except BaseException:
            self.close()
            raise

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()

    def close(self):
        if self.handle:
            self.lib.cm_free(self.handle)
            self.handle = None
        if self.temporary is not None:
            self.temporary.cleanup()
            self.temporary = None

    def _check(self, rc):
        if rc:
            raise _error(self.lib)

    def geometry_pool(self, coordinates, metadata, genome_len, *, candidate_mask=7):
        return NativeReferencePool(self, coordinates, metadata, genome_len,
                                   candidate_mask=candidate_mask)

    def sample_reference(self, pool, jobs):
        return sample_batches(self, pool, jobs)

    def add(self, pool, ids):
        # Native traversal consumes the exact sampled CSR rows directly; no np.repeat,
        # selected-block copies, or Python per-window operations.
        geometry = getattr(pool, '_native_geometry', None)
        if geometry is None:
            geometry = tuple(u64_geometry(getattr(pool, key)) for key in ('starts','ends','indptr'))
            pool._native_geometry = geometry
        starts, ends, indptr = geometry
        ids = _u64(ids)
        result = C.c_uint64()
        self._check(self.lib.cm_add(self.handle, _ptr(starts), _ptr(ends), len(starts),
                                    _ptr(indptr), len(indptr), _ptr(ids), len(ids), C.byref(result)))
        return result.value

    def canonical_threshold(self, threshold):
        return 0 if self.unit_windows else threshold

    def stats(self, profile, threshold=0):
        if profile is None:
            return (0, 0, 0)
        key = (profile, self.canonical_threshold(threshold))
        if key not in self.stats_cache:
            result = (C.c_uint64 * 3)()
            self._check(self.lib.cm_stats(self.handle, profile, key[1], result))
            self.stats_cache[key] = tuple(result)
        return self.stats_cache[key]

    def finish(self, complete):
        self._check(self.lib.cm_finish(self.handle, int(complete)))

    def pair(self, left, right, threshold=0):
        key = (left, right, self.canonical_threshold(threshold))
        if key not in self.pair_cache:
            result = Score()
            self._check(self.lib.cm_pair(self.handle, left, right, key[2], C.byref(result)))
            intersection, union = result.intersection, result.union
            r = result.pearson
            self.pair_cache[key] = dict(
                jaccard=intersection/union if union else None,
                intersection=intersection, union=union,
                jaccard_status='estimable' if union else 'zero_union',
                pearson=r if math.isfinite(r) else None,
                pearson_status='estimable' if math.isfinite(r) else 'constant_or_single_window')
        return self.pair_cache[key].copy()

    def nulls(self, profiles, threshold=0):
        key = self.canonical_threshold(threshold)
        if key not in self.null_cache:
            ids = _u64(profiles)
            j, r = (np.empty(len(ids), dtype=np.float64) for _ in range(2))
            self._check(self.lib.cm_null(self.handle, _ptr(ids), len(ids), key,
                                          j.ctypes.data_as(F64), r.ctypes.data_as(F64)))
            self.null_cache[key] = {
                k: [float(v) if math.isfinite(v) else None for v in data]
                for k, data in (('jaccard',j), ('pearson',r))}
        return self.null_cache[key]

    @property
    def spool_bytes(self):
        return int(self.lib.cm_spool_bytes(self.handle))
