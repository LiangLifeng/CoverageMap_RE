# Optional matched-depth high queries

## Scope locked by the user (2026-11-30)

Problem: queries above `--depth_threshold` currently compare full query coverage
against full references with potentially different depths. Add a selectable
matched-depth comparison while retaining the current default.

The user explicitly selects **R1 + R2 combined target depth**, with the target
bases split in proportion to the original eligible aligned mass of each mate.
For target 5x, the two query arms sum to approximately 5x, not 5x per arm.

Non-goals: changing the low branch, coverage filters, geometry format, source
selection RNG, scoring formulas, null model, thresholds, reference build/update,
or altering existing releases/results. A later user instruction authorizes the
specific 102-query real-data validation described below.

## Inputs and CLI

- Nextflow: `--high_depth_mode full|matched` (default `full`).
- Nextflow: `--high_target_depth D` (no default, required for `matched`).
- Python planner uses `--high-depth-mode` and `--high-target-depth`.
- D must be positive and finite; it is independent of `--depth_threshold` and
  `--min_reference_depth`. Supplying D with `full` is rejected as a conflicting
  option rather than silently ignoring it.
- The original manifest Depth still selects low (`<=depth_threshold`) or high
  (`>depth_threshold`). A low query retains its original behavior in either mode.
- Same-GCF/source exclusions, minimum reference Depth and distinct-sample support
  remain unchanged. Actual eligible read capacity is checked during sampling.

## Sampling and architecture

For high + matched only:

1. Compute integer target bases by rounding D times the authoritative full FAI
   length. Reject targets that cannot represent at least one aligned base.
2. Form the existing low query arms (R1/R2 in read mode, whole pairs in fragment
   mode, otherwise all eligible reads). Allocate integer target bases to arms
   in proportion to their original aligned mass; targets sum exactly to the
   total. Whole read/fragment units are never truncated or repeated in a draw.
3. Sample query arms once with deterministic, separate query RNG keys, using
   the existing nearest permutation-prefix sampler. Check each arm and the
   combined query against the existing sampling_tolerance_bp. Do not increase
   tolerance, upsample, or silently reduce the requested target.
4. Reuse the low reference sampling path. Each reference slot matches the
   **achieved** aligned bases of its corresponding sampled query arm. Repeated
   source slots keep their original weights and independent reference draw RNGs.
   In read mode this compares the matched R1/R2 profiles, whose combined query
   depth is the requested D; a single arm's depth is normally about D/2.
5. Reuse the original reference replacement and support checks for sampled
   references. An unattainable query yields `INSUFFICIENT_QUERY_DEPTH` and
   `NOT_EVALUATED`; reference shortages follow the existing explicit unscored /
   out-of-tolerance behavior. I/O and decoding errors remain execution errors.

Both Python and Rust compact scorers consume the same selected unit IDs. Rust
still handles coverage/scoring only; no geometry rebuild or Rust RNG port is
needed. Use count+3 native profile capacity for sampled references.

## Outputs and resume

Retain mode/target in shared run parameters and summaries. In the new mode,
`input_query_depth` describes the eligible unsampled query and
`actual_query_depth` describes the sampled query used for scoring. Retain total
and per-arm requested/achieved bases, tolerance status, RNG tokens and selected
unit fingerprints as small score evidence; compact results retain these in
their existing result JSON, without adding per-query sidecar files.
Draw target/actual depths refer to the corresponding sampled mate arm.
Both new settings participate in planned-spec and batch parameter identities;
switching mode/target requires fresh output/work directories.

## Correctness and allowed changes

Allowed implementation files: bin/raw_query_sampling.py, bin/raw_cram_query.py,
raw_query/{main.nf,nextflow.config}, modules/local/raw_query_plan/main.nf,
tests/test_high_depth_matching.py and directly related integration tests,
README and active docs. Geometry extraction/build, native Rust scoring and
existing real inputs are outside scope.

Acceptance: independent dense reconstruction from sampled IDs, total and mate
mass/tolerance/proportion checks, fragment integrity, deterministic reruns,
high-full and low numerical regression, capacity and invalid-option failures,
unchanged source RNG, Python/Rust exact selection/coverage parity and numerical
score/decision parity, compact evidence roundtrip, fresh-directory protections,
and actual strict-v2 Nextflow parameter forwarding/resume/stub using synthetic
data. Local tests precede identical-commit isolated NHB synthetic validation.
No performance or biological detection improvement is claimed.

## User-authorized real validation

After synthetic acceptance, use the exact user-specified NHB manifest:
/home/share/lianglifeng/CoverageMap/Data/step.5.cram_TP_simulation/3.compare/query_10x_102/query_10x_102.tsv.
It contains 102 queries at manifest Depth10 across 23 GCFs. Inspect its current
index/reference/library configuration read-only; preserve all original inputs.
Run full and matched target5 in separate new output/work directories using the
same manifest order, reference pool, seed and other scientific parameters.
Check total/mate achieved depth, statuses, complete draw counts and paired score
differences; do not interpret a TP-only detection change as specificity evidence.
Use the project NHB Slurm policy without memory requests for this real test.

Example additional options:

```bash
--depth_threshold 5 --high_depth_mode matched --high_target_depth 5
```

Original comparison: `--high_depth_mode full` with no high_target_depth.
