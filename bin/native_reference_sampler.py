"""NPZ compatibility bridge and bounded native reference sampling.

NumPy owns the decoded archive buffers and PCG64 instances. Rust borrows
their contiguous integer arrays and calls the original PCG64 C functions.
The scorer receives only compact audit records; selected CSR rows remain
inside the Rust call. Never mutate buffers or use a generator concurrently.
"""
import ctypes as C
from itertools import groupby
from weakref import finalize
import numpy as np

SIZE = C.c_size_t
U64 = C.POINTER(C.c_uint64)
HANDLE = C.c_void_p
EXTRA = ("source_unit_ids", "unit_read_counts", "unit_segment_counts",
         "unit_fragment_ids", "unit_mate_sides")
COORDS = ("starts", "ends", "indptr")
SIDES = {"both": 0, "unpaired": 0, "all": 0, "read1": 1, "read2": 2}


def candidate_mask(sides):
    """Prepare only the arms assigned to this reference; aliases share bit 0."""
    mask = 0
    for side in sides:
        mask |= 1 << SIDES[side]
    return mask


class IntArray(C.Structure):
    _fields_ = [("address", SIZE), ("len", SIZE), ("code", C.c_int32)]

    @classmethod
    def from_array(cls, a):
        if (a.ndim != 1 or a.dtype.kind not in "iu" or not a.dtype.isnative
                or not a.flags.c_contiguous or not a.flags.aligned):
            raise ValueError("Native integer arrays must be aligned, contiguous and native endian")
        return cls(a.ctypes.data, len(a), a.dtype.itemsize * (-1 if a.dtype.kind == "i" else 1))


class Job(C.Structure):
    _fields_ = [("state", SIZE), ("next32", SIZE), ("next64", SIZE),
                ("target", C.c_uint64), ("tolerance", C.c_uint64)]

    @classmethod
    def from_generator(cls, generator, target, tolerance):
        # The NumPy PCG64 C interface is native code, not a Python callback.
        # Each job exclusively owns a distinct bit-generator until join.
        if type(generator.bit_generator) is not np.random.PCG64:
            raise ValueError("Exact native sampling requires NumPy PCG64")
        if not (0 <= target <= np.iinfo(np.int64).max and
                0 <= tolerance <= np.iinfo(np.int64).max):
            raise ValueError("Invalid native target/tolerance")
        interface = generator.bit_generator.ctypes
        return cls(interface.state.value,
                   C.cast(interface.next_uint32, HANDLE).value,
                   C.cast(interface.next_uint64, HANDLE).value, target, tolerance)


class Evidence(C.Structure):
    _fields_ = [(name, C.c_uint64) for name in
                ("profile", "units", "actual", "available", "reads", "fragments",
                 "segments", "blocks")] + [("sha256", C.c_uint8 * 32)]


def bind_sampling(lib):
    signatures = {
        "cm_sampling_abi": (C.c_uint32, []),
        "cm_permutation_probe": (C.c_int, [Job, SIZE, U64]),
        "cm_validate_geometry": (C.c_int, [HANDLE, C.POINTER(IntArray), C.c_uint64, U64, SIZE, U64]),
        "cm_candidates_new": (HANDLE, [HANDLE, IntArray, IntArray, C.c_int32]),
        "cm_prepare_geometry": (HANDLE, [HANDLE, C.POINTER(IntArray), C.c_uint64, U64, SIZE, U64, C.c_uint32]),
        "cm_preparation_free": (None, [HANDLE]),
        "cm_preparation_bytes": (SIZE, [HANDLE]),
        "cm_candidates_from_geometry": (HANDLE, [HANDLE, HANDLE, IntArray, C.c_int32, C.c_uint64]),
        "cm_candidates_free": (None, [HANDLE]),
        "cm_sampling_workers": (SIZE, [HANDLE, HANDLE, C.c_uint64]),
        "cm_sample_profiles": (C.c_int, [HANDLE, HANDLE, C.POINTER(IntArray),
                                         C.POINTER(Job), SIZE, C.POINTER(Evidence)]),
    }
    for name, (restype, argtypes) in signatures.items():
        fn = getattr(lib, name)
        fn.restype, fn.argtypes = restype, argtypes
    if lib.cm_sampling_abi() != 2:
        raise ValueError("Unsupported native reference sampling ABI")
    # Admission must prove exact order AND RNG-state compatibility on the
    # actual installed NumPy, rather than trusting its version number.
    for seed in (401, np.array([9, 13, 41, 73], dtype="<u4")):
        for n in (0, 1, 2, 17, 256, 257, 1025):
            expected_rng = np.random.default_rng(seed)
            native_rng = np.random.default_rng(seed)
            expected = expected_rng.permutation(np.arange(n, dtype=np.intp))
            order = np.empty(n, dtype=np.uint64)
            if lib.cm_permutation_probe(Job.from_generator(native_rng, 1, 0),
                                        n, order.ctypes.data_as(U64)):
                raise ValueError("Native PCG64 permutation probe failed")
            if (not np.array_equal(order, expected)
                    or native_rng.bit_generator.state != expected_rng.bit_generator.state):
                raise ValueError("Native shuffle is incompatible with installed NumPy permutation")


def _integer(a):
    a = np.asarray(a)
    if a.ndim != 1 or a.dtype.kind not in "iu":
        raise ValueError("Native geometry requires one-dimensional integer arrays")
    return np.require(a, dtype=a.dtype.newbyteorder("="), requirements=["C", "A"])


def u64_geometry(a):
    """Zero-copy view for validated native int64/uint64 coordinate arrays."""
    a = _integer(a)
    if a.dtype.itemsize == 8:
        return a.view(np.uint64)
    return np.ascontiguousarray(a, dtype=np.uint64)


class NativeReferencePool:
    """Read-only NumPy-backed reference pool, with validation/mass in Rust.

    The underlying NPZ schema and archive reader remain unchanged. Keep the
    decoded arrays alive through scoring, and do not copy 64-bit coordinates.
    """
    def __init__(self, scorer, coordinates, metadata, genome_len, *, candidate_mask=7):
        if not isinstance(candidate_mask, (int, np.integer)) or not 0 <= candidate_mask <= 7:
            raise ValueError("Invalid candidate side mask")
        self.genome_len = int(genome_len)
        for name, value in zip(COORDS, coordinates, strict=True):
            setattr(self, name, _integer(value))
        for name in EXTRA:
            setattr(self, name, _integer(metadata[name]))
        if not len(self.indptr):
            raise ValueError("Invalid native unit pointers")
        self.unit_bases = np.empty(len(self.indptr)-1, dtype=np.int64)
        original = tuple(getattr(self, name) for name in (*COORDS, *EXTRA))
        views = (IntArray * 8)(*(IntArray.from_array(a) for a in original))
        total = C.c_uint64()
        # Validate every row, derive its mass and prepare all requested mate
        # summaries/membership in one pass. No change to archive contents.
        self._preparation = scorer.lib.cm_prepare_geometry(
            scorer.handle, views, self.genome_len, self.unit_bases.ctypes.data_as(U64),
            len(self.unit_bases), C.byref(total), int(candidate_mask))
        if not self._preparation:
            scorer._check(-1)
        self._release_preparation = finalize(
            self, scorer.lib.cm_preparation_free, self._preparation)
        self._preparation_scorer = scorer
        self.total_bases = total.value
        self._native_geometry = tuple(u64_geometry(a) for a in original[:3])
        self._sample_buffers = (*self._native_geometry, *original[3:], self.unit_bases)
        for a in (*original, *self._sample_buffers):
            a.setflags(write=False)
        self._sample_arrays = (IntArray * 9)(*(IntArray.from_array(a) for a in self._sample_buffers))

    def __len__(self):
        return len(self.unit_bases)

    def close(self):
        """Release per-reference native membership as soon as its draws finish."""
        self._release_preparation()
        self._preparation = None

    @property
    def preparation_bytes(self):
        """Native retained bitmap capacity; excludes existing NPZ arrays."""
        if not self._release_preparation.alive:
            return 0
        return self._preparation_scorer.lib.cm_preparation_bytes(self._preparation)

    @property
    def nbytes(self):
        return sum(a.nbytes for a in self._sample_buffers)


def sample_batches(scorer, pool, jobs):
    """Yield (draw_id, Evidence) in input order, with bounded Rust concurrency.

    jobs: (draw_id, mate_side, target_bases, tolerance_bp, Generator).
    Consecutive jobs with the same candidate side share one ordered index,
    including varying target/tolerance. Geometry validation has already
    computed all requested summaries; only set-bit enumeration (or the
    low-memory role-only fallback) remains. Keep one active candidate handle.
    """
    if pool._preparation_scorer is not scorer or not pool._release_preparation.alive:
        raise ValueError("Native reference preparation is closed or belongs to another scorer")
    for side, group in groupby(jobs, key=lambda j: SIDES[j[1]]):
        group = list(group)
        maximum = np.iinfo(np.int64).max
        if any(not (0 <= j[2] <= maximum and 0 <= j[3] <= maximum) for j in group):
            raise ValueError("Invalid native target/tolerance")
        target = max(j[2] for j in group)
        handle = scorer.lib.cm_candidates_from_geometry(
            scorer.handle, pool._preparation, IntArray.from_array(pool.unit_mate_sides),
            side, target)
        if not handle:
            scorer._check(-1)
        try:
            workers = scorer.lib.cm_sampling_workers(scorer.handle, handle, target)
            if not workers:
                scorer._check(-1)
            for start in range(0, len(group), workers):
                batch = group[start:start+workers]
                # Retain each Generator (and cached ctypes interface) in batch
                # until the Rust call returns after all workers have joined.
                requests = (Job * len(batch))(
                    *(Job.from_generator(j[4], j[2], j[3]) for j in batch))
                results = (Evidence * len(batch))()
                scorer._check(scorer.lib.cm_sample_profiles(
                    scorer.handle, handle, pool._sample_arrays, requests,
                    len(batch), results))
                for job, result in zip(batch, results, strict=True):
                    yield job[0], result
        finally:
            scorer.lib.cm_candidates_free(handle)
