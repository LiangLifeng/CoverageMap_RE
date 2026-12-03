# Native Query Engine V2.1 — fused reference preparation

## Baseline and scope

Parent: 6660cf6ab57df0da813245467d367274a7dd014d (NHB-validated V2, PR #4).
The NHB D1000 q00001597 / 8 CPU benchmark measured 66.58 s for NPZ +
numeric validation and 42.55 s for candidate preparation (109.13 s combined).
The latter was 7.87 s in PR #3. The goal is to reduce their **combined**
cost, not simply move accounting from candidate preparation to NPZ loading.

No changes to the NPZ/SQLite database, sealed manifests, reference selection,
replacement, coordinate/mass validation, read/fragment rules, full permutation,
PCG64, seeds, nearest-prefix rule, tolerance, Jaccard, Pearson, null, decision,
or the existing profile/spool engine. No database rebuild. No lazy sampling.

## Implementation

- Compute required side mask from the assigned draw slots before opening each
  reference. Full-reference/legacy paths request mask 0. All/both/unpaired
  share bit 0; read1/read2 use bits 1/2.
- During the original full CSR/metadata validation pass, compute requested
  candidate counts, available bases, and minimum positive unit mass. Build
  one compact membership bit per row for each required mate side.
- A complete all-unit axis is implicit; it never needs a membership bitmap.
  Materialize mate-specific indices in ascending original row order using
  set-bit enumeration. No source ID sorting or permutation changes.
- The pool owns only summaries and optional membership bitmaps; the current
  consecutive side group owns one materialized index. Contiguous jobs of the
  same side reuse this index even with differing target/tolerance. Batch
  admission uses the maximum target within the group; individual Job targets
  and tolerance are unchanged.
- Bound bitmap capacity by one eighth of the sampling workspace. Charge
  actual resident bitmap and active candidate capacity against the same
  workspace as permutation/evidence/worker buffers. If allocation or the
  workspace is tight, omit/evict bitmap and enumerate only the validated
  mate-side buffer with dtype dispatch outside the row loop. Never repeat
  the full mass/metadata scan. If retaining optional bitmaps would cost an
  admissible worker slot, evict after materializing the active index.
- Historical unordered source IDs retain exact uniqueness validation;
  optional bitmaps are released first when needed for its sort workspace.
- Python retains the NPZ buffers and original PCG64 states. Release the
  native preparation explicitly when the reference finishes; finalizer
  covers archive validation failures and early destruction. Fused handles
  are bound to the original role buffer and scorer. No persisted candidates.
- Native sampling ABI is now 2 (scoring ABI unchanged). Rebuild the dynamic
  library, keep an isolated checkout and generate a new plan with its own
  code/library identity. Do not load a V2 library using the V2.1 adapter.
  Existing cm_validate_geometry/cm_candidates_new symbols remain for
  isolated oracle and diagnostic use only; production uses cm_prepare_geometry
  and cm_candidates_from_geometry.

The bitmaps encode membership, not the full ordered index array. In the
normal path the index is materialized from the bitmap once per consecutive
side group; if an interleaved side recurs the group may rematerialize it
without scanning masses. This is intentional to keep only one large index
resident. Low-memory fallback scans the role buffer only.

## Release gate (NHB)

Use the current Rust 1.85.1 / Python 3.12.14 / NumPy 2.5.3 environment and
the existing sealed NPZ bundle. Run offline builds and tests:

    cargo test --offline --locked --manifest-path native/coverage_query/Cargo.toml
    cargo build --release --offline --locked --manifest-path native/coverage_query/Cargo.toml
    export COVERAGEMAP_TEST_RUST_LIB="$(realpath native/coverage_query/target/release/libcoverage_query_native.so)"
    # Use the existing LP64 OpenBLAS location.
    python -m compileall -q bin tests
    python -m pytest -q tests/test_native_reference_sampler.py tests/test_native_query_engine.py tests/test_native_reference.py tests/test_high_depth_matching.py tests/test_reference_replacement.py tests/test_raw_query_vnext.py
    python -m pytest -q tests/

New tests cover bitmap and forced role-only paths, all eight integer role
dtypes, 0/1/63/64/65/127/128/129/193 unit boundaries, empty candidates,
selective masks, workspace eviction, historical unordered IDs, mixed targets,
interleaved arms, ordered ID SHA256, RNG state, profile evidence and cleanup.
The new code has not been compiled in the authoring environment; these are
mandatory test gates, not reported passes.

Paired performance: direct V2 vs V2.1 on the existing four audit queries.
Start with D100 at 1/4/8 CPU; run D1000 q00001597 and q00003350 at 1/4/8
CPU. Reuse frozen source choices, seed, tolerance, 1bp and budgets. Alternate
version order; repeat the longest case if cache/node variance obscures gains.
Measure both versions on the same node and affinity, not historical wall
times alone. Include a real high-depth matched and negative/partial query
if already available; otherwise explicitly distinguish synthetic coverage.

Record:
1. NPZ load + validation + fused summaries/membership (new cm_prepare_geometry).
2. Candidate index materialization (new cm_candidates_from_geometry).
3. Sum of stages 1 and 2, for comparison with V2.
4. Sampling/profile, Gram, null, final wall and CPU; peak process RSS.
5. Requested side mask, bitmap bytes before/after materialization, actual
   workers, number of candidate materializations, role-only fallbacks. Exclude
   all-unit and empty-side cases from inferred fallback counts.
6. Full per-draw source selection, ordered ID hash, PCG64 initial/final state,
   UnitDraw counts/mass/status, profile evidence, pair/null, decisions and
   compact result equivalence; thread-count invariance.

Do not count moved time as saved time. Report any combined regression or
reduced throughput, and any memory/CPU tradeoff. The V2.1 target is no
scientific differences and lower combined preparation cost without losing
the V2 parallelism/memory advantage. No numerical speedup is claimed before
the paired real-data test.

Do not stop existing jobs, alter the sealed database or replace its
production native library in place. Candidate remains draft until release
gates and review pass. Database-format optimization is a later version.
