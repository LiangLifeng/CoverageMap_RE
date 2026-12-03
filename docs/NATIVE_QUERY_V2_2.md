# Native Query Engine V2.2

V2.2 builds on V2.1 `dbfce17845fb8a7318291fdf901914c231383be9`. The native
sampling ABI remains 2. Rebuild the library in an independent release
directory and pin the library digest in each new plan.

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
