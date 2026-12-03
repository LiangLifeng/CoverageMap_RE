# Native Query Engine V2.2

The 2026-12-03 NHB freeze uses source commit
`7263d6e56945c1886b5ab89bc2608364c5be9802` and sampling ABI 2. The default
release library has SHA256
`2d93a6f0ab8953007bf272f4a09bb8afb800f57c5b8d3f48aab27cb178f449ac`.
It was built on x86_64 Linux GNU with Rust and Cargo 1.85.1 using
`cargo build --release --offline --locked` and default features.

PRs [#3](https://github.com/LiangLifeng/CoverageMap_RE/pull/3),
[#4](https://github.com/LiangLifeng/CoverageMap_RE/pull/4),
[#5](https://github.com/LiangLifeng/CoverageMap_RE/pull/5), and
[#6](https://github.com/LiangLifeng/CoverageMap_RE/pull/6) form an ancestry
chain through the frozen commit. The `native-query-v2.2` tag identifies the
tested source. The unified development branch adds release documentation
after that commit. The [NHB run guide](NHB_NATIVE_QUERY_V2_2.md) describes
the versioned installation, runtime receipts, and compatible planner.

NHB acceptance compared 13,000 draws in 13 paired runs against V2.1.
Ordered selected IDs, PCG64 state, counts, evidence, statistics and compact
results matched. Across the six primary pairs, sampling CPU fell 13.87%
and summed end-to-end wall time fell 8.31%. The long-tail 1 CPU case measured
1.8% longer on the first pair and 7.4% shorter after reversing run order.
The full acceptance report is in the PR and the frozen NHB release.

## Sampling and profiles

- The full descending Fisher–Yates shuffle calls the original NumPy PCG64
  callbacks. It selects the 32-bit or 64-bit callback by the current interval
  bound and reuses the rejection mask across intervals with the same highest
  set bit. Each draw initializes its ordered permutation from the original
  candidates, preserving narrow indices where available.
- The 1 bp profile path checks selected CSR rows while emitting their depth
  events. One sweep writes depths and computes the exact integer moments,
  coverage counts, and occupancy bits. Profiles are still serialized and
  published in the original order by the calling thread. The wider-window
  path retains its event budget and breadth thresholds.
- The sealed NPZ contract, reference selection and replacement, seed policy,
  nearest prefix, evidence, spool format, and scoring rules are unchanged.
  There is no new Rust dependency.

## Optional kernel trace

The default offline release build contains no kernel timing interface.
A separate 64-bit Linux diagnostic build can use:

```sh
cargo build --release --offline --locked --features kernel-timing \
  --manifest-path native/coverage_query/Cargo.toml
```

After scoring, the diagnostic caller reads the event count with
`cm_kernel_timing_count` and copies the completed trace with
`cm_kernel_timing_copy`. Each event contains six consecutive C `uint64_t`
values in this order: phase, monotonic start ns, monotonic end ns, thread CPU
ns, buffer capacity bytes, allocation count. Phase values are defined in
`src/kernel_timing.rs`. Only read events after the synchronous query has
returned. Timing and capacity collection are compiled out of the default
library.

Sum thread CPU within each phase and take the union of related wall intervals.
Report the caller's worker-phase wall and process CPU separately. Join wall
includes wait for running workers, and the inclusive profile insert contains
spool time. Exclude the nested spool event when reporting profile construction
and never add worker-phase or join wall to the worker phase components.

## Verification

Compare the two releases on identical sealed inputs and full 1,000-draw
plans at 1, 4, and 8 CPU. Run the matched plain builds for end-to-end results
and match the diagnostic builds for attribution. Validate ordered ID hashes,
complete PCG64 state, selected mass, evidence, similarity, null distributions,
decisions, and reopened compact outputs across builds and CPU counts.
The sampler fixture also probes mask boundaries with a cached PCG64 word.
The unit-profile fixture verifies the spool and occupancy across a partial
final 64-bit word.
