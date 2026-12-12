# Rust raw-query engine — NHB developer handoff (candidate, NOT production-ready)

Base: 7f33119d2dfc66148aa18e2ae03c633a10ef3a3d, frozen baseline. This is a new research/development branch, not a replacement of the running Result_16. No production jobs should be stopped, modified or reused. The old 127 tests are baseline evidence only. Chat environment has neither cargo/rustc nor Nextflow nor NHB; compilation, parity, scheduling and performance are not yet verified. Do not present the candidate as released.

## Scientific / engineering contract

- Preserve exact GCF-concat coordinates, M5 strict/geometry_only, source choice, R1/R2 vs fragment, original permutation-prefix RNG, selected IDs SHA256, tolerance, replacement and each original draw slot. Python retains CRAM decoding (pysam), deterministic NumPy sampling, SQLite planning, and small score statistics. Rust owns coverage generation directly from selected CSR units, exact integer moments, packed states, tiled Gram, pair and null calculations. Do not port RNG until frozen selection parity can be proven. No dense Python matrix is allocated by the Rust compact path.
- For 1-bp windows breadth states are identical for all legal thresholds. Rust stores a single bitset/profile and memoizes scores. Full-depth identical reference source uses one profile; repeated slots still contribute to the original upper-triangle reduction, excluding only self-slot.
- For Pearson calculate exact integer cross-products in float64 GEMM (only within nonnegative integer exact sum-of-squares <=2^53); centered variance/covariance from integer moments, retain +1e-12 denominator and constant status. Numeric evaluation order differs from old centered float64 dot products; exact mathematical degeneracy may differ from rounding artifacts in old results. No automatic tolerance-based decision change. All differences require explicit review, including near-zero null SD, p=alpha, minimum/empirical ties.
- Rust compact requires authoritative FNA/FAI catalog, sealed reference geometry, explicit built shared library and LP64 OpenBLAS. Lossless/legacy catalog remains explicit Python baseline, NOT automatic fallback. Existing result directories and raw-query compact schemas are not overwritten; use fresh isolated directories for the new code and each resource setting.
- Memory: workspace budget includes packed state reserve, Gram/pair tables, coverage temporary vectors, tile, but caller-owned decoded geometry, NumPy sampling, BLAS internal buffers and filesystem page cache are additional. It is not a hard process RSS guarantee. Scratch spool uses adaptive u8/u16/u32/u64 depth values (6M x 1000 low draws -> ~6 GB if all <=255; can be larger). Gram still O(U^2 W), Jaccard ~O(U^2 W/64), U unique profiles. No promise of fast runtime; measure. Local scratch space and concurrency both matter. Do not mmap or copy the old 96 GB matrices as a workaround.

## Mode and process inventory

| Process | lifecycle | necessity / I/O / resource |
|---|---|---|
| RAW_REFERENCE_PLAN | reference | index -> unique GCF build specs; 1 CPU, inventory only |
| RAW_REFERENCE_BUILD | reference | GCF geometry bundle; read sources and authoritative FASTA, exact alignment blocks; 1 CPU (pysam currently serial); groups independent; immutable per-group directory, reuse valid prior groups |
| RAW_REFERENCE_SEAL | reference | validate all expected group manifests and receipts, atomic bundle manifest; 1 CPU, true reference barrier |
| RAW_QUERY_PLAN | batch admission | verify library ABI/identity, bundle/index/policy, source and archive inventory, batch parameters; 1 CPU; no reference decoding |
| RAW_QUERY_CHUNK | sample | sequential query units within each chunk, native fused kernel, per-query local scratch, actual task.cpus, publish result before cleanup; default one query/chunk until throughput data |
| RAW_QUERY_CHUNK_COLLECT | cohort | true completion barrier, authoritative shared result identity and roster; no re-score, distinguish error receipts/missing receipts; 1 CPU (currently accumulates score-level summaries, streaming cohort collector still to validate/improve) |

Reference mode accepts prior compatible sealed groups, but currently new reference index revisions need a new bundle root; incremental cross-index reuse and per-source sharding within a large GCF are future release gates. Group archives are NPZ, not yet native mmap. Sealed shared storage is trusted immutable; build records SHA256, query checks manifest identity, file stat and NPZ read validation, not a full per-query SHA256 of all archives. Full corruption audit and bundle read-only permissions must be checked before deployment. Reference archive reread per query remains; no reference CRAM decode in Rust query mode.

## Build (offline)

From checkout root on NHB with existing Rust >=1.70 and the existing Python environment (numpy/pysam/pytest):
    cargo test --offline --locked --manifest-path native/coverage_query/Cargo.toml
    cargo build --release --offline --locked --manifest-path native/coverage_query/Cargo.toml
    export NATIVE="$(realpath native/coverage_query/target/release/libcoverage_query_native.so)"
    export BLAS="/absolute/path/to/LP64/libopenblas.so"
    export COVERAGEMAP_TEST_RUST_LIB="$NATIVE"
    export COVERAGEMAP_TEST_BLAS_LIB="$BLAS"
    python -m pytest -q tests/test_native_query_engine.py
    python -m pytest -q

Do not install packages inside worker jobs. Validate LP64 OpenBLAS, not ILP64 or NumPy wheel's private suffixed symbols; runtime probe fails closed. Record cargo/rustc, Python, NumPy, pysam, BLAS versions and ldd of shared libraries. If Rust cannot compile, fix in candidate branch and report exact logs before attempting NHB runs.

## Actual production entry (start with synthetic index/manifest, then representative real inputs)

Use absolute paths, independent work/out dirs and explicit environment override. Set INDEX, MANIFEST, REF_BUNDLE, SCRATCH, CONDA_ENV, NATIVE, BLAS, RUNROOT to existing locations in isolated test area. Run reference first, once per index and scientific geometry policy:
    nextflow run raw_query/main.nf -profile slurm,nhb \
      -work-dir "$RUNROOT/work-reference" --run_mode reference \
      --index "$INDEX" --reference_geometry_dir "$REF_BUNDLE" \
      --min_reference_depth 5 --sampling_unit read --m5_policy strict \
      --coverage_conda_env "$CONDA_ENV" --outdir "$RUNROOT/reference-report"

Size build jobs by actual read geometry. Verify bundle.json and group counts, archive hashes, and read-only policy. Re-run reference separately and verify no source re-decode for unchanged groups.

    nextflow run raw_query/main.nf -profile slurm,nhb \
      -work-dir "$RUNROOT/work-query-c4" --run_mode query --query_engine rust \
      --manifest "$MANIFEST" --index "$INDEX" --reference_geometry_dir "$REF_BUNDLE" \
      --query_native_library "$NATIVE" --query_blas_library "$BLAS" \
      --query_native_memory_mib 2048 --query_native_scratch_mib 32768 \
      --query_cpus 4 --query_chunk_size 1 \
      --query_tmp_dir "$SCRATCH" --result_storage compact --diagnostics false \
      --window_size 1 --reference_draws 1000 --min_samples 9 --min_reference_depth 5 \
      --depth_threshold 5 --sampling_unit read --m5_policy strict \
      --alpha 0.05 --coverage_unit percent \
      --jaccard_methods normal,empirical,minimum,bootstrap \
      --coverage_conda_env "$CONDA_ENV" --outdir "$RUNROOT/query-c4"

Match ALL science parameters and source manifests to frozen baseline, including replacement policy, seed, coverage alignment policy, thresholds and bootstrap options. Example assumes defaults where omitted. Use separate out/work for each run; do not resume old Result_16. For Python legacy baseline use explicit --query_engine python and distinct paths; for >1M genomes run Python only if site allows, not a 6M uncontrolled OOM. Use independent synthetic reference truth for scale. Existing Python Nextflow tests now pass explicit engine choice.

## Thread / resource experiments (mandatory)

The trial uses 4 CPUs/query, chunk size 1, 2 GiB native workspace and a 32 GiB per-query scratch cap. The scheduler supplies its default task memory when `--reference_build_memory` and `--query_memory` are omitted. These optional parameters request task memory where site configuration allows it. Nextflow and the executor manage task concurrency by default. Leave both maxForks parameters unset for ordinary runs.
- Actual task.cpus -> scorer threads. BLAS gets at most task.cpus; Rust pair stage uses up to task.cpus scoped threads, stages sequential, no active nested parallelism. Python NumPy BLAS is set to 1; reference build single CPU, multiple GCF jobs independently. Sampling and profile build currently serial; profile per-stage time before parallelizing, avoid multiplying geometry/scratch buffers. OpenBLAS may keep idle worker threads resident, distinguish active runnable threads from thread count.
- For an explicitly budgeted throughput experiment, record the total CPU budget and sweep 1, 2, 4, 8 and 16 CPUs per query. When the experiment specifies a task concurrency cap, use `--query_max_forks` for query tasks or `--reference_build_max_forks` for reference build tasks in that run. Document the cap and the memory and scratch budget alongside the measured throughput. Compare 1 vs 4 vs 16 queries/chunk only on small genomes.
- Verify Slurm cpus-per-task, memory, time, affinity, observed runnable threads, CPUTimeRAW/TotalCPU, allocated CPU-hours, max RSS including parent and child, cgroup memory.current/peak/events (file cache included), scratch peak and shared/local I/O. Gather stage timestamps for decode, sampling/profile generation, Gram, similarity/null, evidence. Measure whole queue makespan, samples/hour, time to first scorer and p95 tail. An explicit maxForks cap applies per process per run. Site scheduling policies apply across concurrent workflows.
- For 6 Mb x 1000 draws ws1, initial target peak RSS <=8 GB, challenge <=4 GB after measurement. This is a target, not passed. Benchmark 13 kb/1 Mb/3 Mb/6 Mb/10 Mb, both arms and 1/1000 draws boundary (1 draw must be rejected), coverage bias, high depth and variable max depth. Include 6 Mb 1000 *distinct* low profiles, not just high duplicate profiles. 16 CPUs must show improvement in fixed-budget samples/hour to be used.

## Gate matrix and failure investigation

1. Compile, native unit tests, independent dense truth and existing regressions. Compare selected IDs, source IDs, per-draw mass, coverage, integer intersection/union exactly. Pearson per pair/null <=1e-12 absolute provisional tolerance, no tolerance for detection/status or any of four methods. Test threshold grid, short final bin, contig boundary, read/fragment, R1/R2, strict/geometry_only, replacement, zero coverage, constant vectors, degenerate null, ties, all-identical and mixed repeated draws, budget rejection and partial failures. Record disagreements even if numerical tolerance passes; do not relax tests to get green.
2. Two independent actual Nextflow query runs with sealed same reference, separate work/out and no -resume: reference tasks submitted 0, reference decode 0, no missing samples; new query consumes same bundle. Missing/corrupted required reference must fail before scorer starts. Test real DAG, empty roster, duplicate inputs, all failures, tail chunks. Existing global cohort barrier justified only for final completeness. Need verify full independent checkpoint and atomic publication under crashes, including SIGKILL during directory publication. Not yet production-approved.
3. Fault injection: native child SIGTERM and SIGKILL, parent/chunk interruption, incomplete receipts, retry in isolated directory. Stage events persist in failure_audits/query_id/attempt-*/events.jsonl and stages.jsonl; attempt UUID, parent/child PID, UTC time, node, job/step, signal, cumulative children RSS. Signal stops current chunk, no automatic retry. Re-run unchanged identity manually, successful query reused; previous error results archived, missing unstarted items remain missing. Batch mismatch fails before fan-out, logs field names. Test success/failed/missing counts and preserve logs. Whole-job kill may leave partial temporary dirs; explicit recovery tooling and circuit breaker across chunks remain unfinished.
4. NHB incident (read-only): reconcile job 1412457, q00001428, query timestamp with sacct -j 1412457 --format=JobID,JobName,State,ExitCode,DerivedExitCode,NodeList,ReqMem,AllocCPUS,MaxRSS,Elapsed,Start,End; compare scontrol show job and available slurmstepd logs. Identify process cgroup from /proc/PID/cgroup while running; compare memory.events oom/oom_kill deltas, memory.peak, kernel OOM record / admin signal logs. SIGKILL or SIGTERM alone, parent surviving, or empty stdout do not prove OOM. Preserve raw evidence, timezones and unavailable logs; ask NHB administrator for historical cgroup/kernel evidence if necessary. This is separate from confirmed old dense-memory architecture flaw.
5. Only after A-E gates on synthetic and small real samples, run controlled larger cohorts. Publish exact commit, commands, result hashes, test counts, traces, timings, resource metrics, errors and explicit release blockers. No full production run based on this handoff alone.

## Remaining architecture work

- Rust native CRAM geometry and sampling metadata loops still Python/pysam/NumPy; migration of these stages requires frozen RNG and source unit order proof. Do not claim complete Rust rewrite.
- Tiled Gram is exact but may be compute intensive; benchmark alternative interval/RLE or exact profile dedup for low branch, and avoid new scientific approximations. Improve per-stage resource-aware scheduling only after data. The candidate deliberately does not silently change scientific outputs or depth/window/draw defaults.
- Reference build scaling within very large GCF, archive mmap/reuse, full mode composition, streaming collector, atomic crash recovery, cross-chunk circuit breaker, and complete production release gates are not yet finished.
