# Native query engine V2: existing NPZ database, exact reference sampling

## Scope and status

Development candidate based on PR #3 (23024f3). No database rebuild, no
change to the NPZ schema, reference/update workflow, sealed manifests,
reference choice/replacement, high-depth policy, scientific thresholds,
Jaccard/Pearson/null or decision implementation. Rebuild the native library
and generate an isolated new plan; do not reuse old code-identity outputs.

Python continues to open the existing NPZ archives (including metadata and
M5/layout checks), and owns the NumPy buffers and the original independent
PCG64 seed states. Rust now validates the integer CSR and per-unit metadata,
derives unit masses, prepares candidate IDs and available mass once per
reference/arm, performs the original descending Fisher-Yates masked-rejection
shuffle using NumPy's native PCG64 C function pointers, selects the nearest
nonempty prefix, calculates read/fragment/segment/block counts and ordered
source-ID SHA256, and adds the selected CSR rows directly to the existing
profile engine. The selected arrays never cross back to Python. For normal
64-bit native-endian arrays the geometry interface uses a zero-copy view;
other integer widths are normalized for the existing u64 profile kernel.

Parallelism: distinct per-draw RNGs can execute on scoped Rust threads.
Workers and batch size are bounded by the native scorer's available
event/tile workspace; 32-bit permutation storage is used when the source
index range permits. Non-unit windows retain half of the event workspace
for scoring. The original engine writes profiles sequentially in frozen
draw order. The budget covers native sampling temporaries, not the NPZ
arrays/derived masses owned by the caller, allocator and BLAS internals.
Measure real RSS before increasing concurrency. An insufficient workspace
raises a native infrastructure error rather than silently changing sampling.
Admission probes the installed NumPy for exact selected order and RNG state.

This is the first V2 integration, not the final Rust-only reader. Pure-Rust
NPZ/ZIP decoding, query-CRAM extraction and the one-time high-depth query
sampling remain outside this change; high-depth full-reference scoring
uses the existing native profile and full-reference evidence path.
Full permutation remains O(N) and preserves RNG state; lazy permutation
and a redesigned database are deliberately out of scope for this version.
No measured end-to-end speedup or compile result is claimed yet.

## NHB release gate (mandatory)

Use an isolated checkout and work/output directories; do not stop production
or alter reference archives. Pin the actual commit, environment and NumPy
version. Build with the existing dependency-free/offline Rust setup:

    cargo test --offline --locked --manifest-path native/coverage_query/Cargo.toml
    cargo build --release --offline --locked --manifest-path native/coverage_query/Cargo.toml
    export COVERAGEMAP_TEST_RUST_LIB="$(realpath native/coverage_query/target/release/libcoverage_query_native.so)"
    # Set COVERAGEMAP_TEST_BLAS_LIB to the production LP64 OpenBLAS library.
    python -m pytest -q tests/test_native_reference_sampler.py tests/test_native_query_engine.py tests/test_high_depth_matching.py tests/test_raw_query_vnext.py

Run the existing reference/replacement, geometry, compact-output and
Nextflow regression suites as well. Any failure, RNG mismatch, missing
symbol, memory admission failure or profile/decision difference blocks
deployment. Do not replace the existing running native .so in place.

Paired real data: PR #3 vs V2, four audited queries q00001597, q00000609,
q00003010, q00003350. Use the same sealed reference, frozen source choices,
draw numbering/seed, sampling unit, tolerance, threshold and statistics.
Use D100 first, then D1000 for one long-tail and one ordinary query.
Compare 1/2/4/8 requested CPU threads on the same hardware with the same
workspace budget; measure actual active workers and peak RSS. Keep geometry
loading/validation, candidate preparation, sampling/evidence/profile
batches, Gram and null timing separate. Report source-order hashes, per-draw
fields and final result equivalence, CPU time, wall time, peak RSS and I/O.
Check both low and high-depth matched modes; include unstratified, paired
fragment, empty candidate and historical unordered-ID fixtures.

Report:
- exact selected-ID SHA256 and RNG-state parity on the deployed NumPy;
- per-draw aligned mass, counts, tolerance/status, intersection/union and
  Jaccard; Pearson with existing numeric contract; null and decisions;
- worker admission, total and phase wall/CPU, RSS and maximum draw size;
- whether full permutation remains the residual hot path.

Keep output identity separate between versions. Do not merge the candidate
or switch production until the real NHB acceptance and code review pass.
