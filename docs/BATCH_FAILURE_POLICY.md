# Batch failure policy

Applies to every process reachable from raw_query/main.nf: five reference/update
stages, query planning, chunk execution, collection and diagnostics.

- Treat exits 137/143 as suspected OOM for recovery, without asserting the signal
  sender. Exit75 is retryable transient I/O. Default two retries, then ignore the
  failed task so independent branches finish; workflow.failOnIgnore keeps the
  overall exit nonzero. Deterministic input/identity/corruption errors are not retried.
- CPU reservations double per attempt, capped at max(base,48) by default. Decode
  workers, query threads and plot workers stay fixed across attempts. Source
  workers are separately configurable and default1. Native workspace and scientific
  batch identity never change merely because the reservation increases.
- NHB uses no memory requests. Default retries increase CPU reservations in the
  normal cpu/tai queues, reducing this workflow's possible colocated task density.
  CPU reservations are not a hard RAM limit. Optional
  `--nhb_retry_exclusive true` requests node exclusivity on retries; it can wait
  substantially longer for a whole node. Neither mode cancels/preempts other jobs.
  Shared filesystem I/O and an intrinsically oversized task remain limitations.
  For Rust queries, query_memory is still an explicit caller budget checked against
  the native workspace/headroom; NHB does not pass that budget to Slurm as --mem.
- Published source shards and GCFs are validated and reused on task retry, even
  if publication completed before the receipt was written. Never remove or replace
  incompatible/unowned state. New update generations still consume only formally
  published GCFs, not old incomplete generations.
- A failed source or inventory does not abort unrelated GCFs. Final seal compares
  the full target roster; missing groups produce failure_summary.json in that
  generation and no complete bundle. Query collection retains explicit ERROR /
  NOT_EVALUATED rows and PARTIAL_FAILURE, never converts execution failure to negative.
- Plans/collectors/diagnostics retry signals too, using new task work directories;
  published batch parameter and source identities remain unchanged.

Acceptance: signal-first success, exhausted retries with healthy work finishing,
fixed workers despite CPU growth, reference publication-before-receipt replay,
query child signal propagation and healthy query reuse, no incomplete seal,
strict-v2 real/stub DAG and actual NHB Slurm CPU/no-memory wrappers; optional
exclusive submission is inspected separately without promising its start time.
No live production process or prior release is modified by deploying this candidate.

