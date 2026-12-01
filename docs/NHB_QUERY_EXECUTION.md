# NHB query execution policy

The query implementation is d8a815f: matched high-depth scoring, the parallel
reference/update DAG and bounded resource retries. Select matched5 with
`--high_depth_mode matched --high_target_depth 5`. The target is R1+R2 combined;
the original manifest Depth still selects the low/high branch.

## User-confirmed site configuration (2026-12-01)

Use `-profile slurm,nhb -c conf/nhb_unrestricted.config -qs 0` with the existing
query arguments. The config corresponds to the policy already parsed and
installed on NHB after the production timeout investigation:

- No explicit process runtime limit; remove any `--query_time` argument.
- No process concurrency cap; remove any `--query_max_forks` argument.
- Executor queueSize0 means unlimited submissions, avoiding the base profile's
  default100. No submitRateLimit is added. Site/QOS limits still apply.
- No Slurm memory request on NHB. Scorer threads/CPU requests and native workspace
  admission remain as configured; query_memory is a caller-budget check.
- Codes75/137/140/143 receive bounded retries (default2).140 can arise from the Slurm
  pre-time-limit USR2 signal and must not be silently excluded from recovery.
  Exhausted tasks remain explicit failures while independent tasks finish.

Do not also pass a positive `-qs`, `--query_max_forks` or `--query_time` when
intending this policy. A specified time limit applies to an entire sequential
chunk, not independently to each query in it. The example does not promise
unlimited physical resources, immediate allocation or a particular runtime.

## Recovery of existing outputs

Keep the original source implementation, scientific arguments, manifest order,
scoring threads, work and outdir when resuming. Use `-resume SESSION_UUID` for the
exact original run. The runner validates successful per-query outputs before
reuse, including healthy outputs inside failed chunks. Do not delete successful
results or silently change sampling/threads to make them appear reusable.

Confirm Slurm is UP and the old controller/jobs are stopped before resubmission.
A failed squeue connection does not prove the queue is empty. Require final
collected completion, missing/error counts and normal controller exit before
claiming whole-run success. The installed production run scripts and session IDs
are site-specific records, not portable defaults for another user's run.

Validation: this site configuration's effective time=null, query maxForks0,
executor queueSize0 and140 retry list were parsed with official Nextflow26.04.6
strict syntax on NHB. No new Slurm/scientific run was performed for this publication
because the controller was down. The underlying d8a815f source had121 synthetic
tests and full/matched102-query real-data acceptance on NHB. This commit changes
no bin script, geometry implementation or scientific scoring rule.
