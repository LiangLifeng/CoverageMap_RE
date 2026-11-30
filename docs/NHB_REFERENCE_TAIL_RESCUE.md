# Emergency reference tail rescue — NHB (candidate)

Base: fa4f2c1b77b05255b5140c8ce59d6bb9283a5f27, the Codex-fixed branch. At 20:33 CST operator reported 9,771 published groups and 25 incomplete; actual roster at execution is authoritative. This tool does not access NHB by itself. It preserves the old reference contract, including the original code hashes, NumPy/pysam versions and GCF IDs. It uses the already deployed Python/pysam extraction for this emergency, with Slurm source-level parallelism; it is **not** a Rust CRAM extractor. No claim of one-hour completion until measured.

## 0. Protect previous work

Do not cancel old jobs yet. Find the actual original RAW_REFERENCE_PLAN work directory containing reference_plan/manifest.json and all group-*.json files. Confirm the root and SQLite index, original environment, and currently running Slurm jobs. Set absolute paths:

    export ROOT=/.../reference_geometry
    export PLAN=/.../work/.../reference_plan
    export INDEX=/.../reference.sqlite
    export RESCUE=/.../reference_geometry_tail_rescue
    export REPO=/.../CoverageMap_RE
    export PY=/.../conda-env/bin/python
    export SCRIPT="$REPO/bin/raw_reference_tail_rescue.py"

RESCUE must be separate but on same filesystem, not nested in ROOT. Do not overwrite or move original published groups.

For each live old group task, derive its group ID from its staged group-*.json and map its actual .group-*/pending path from process/open files or trace (not guessed by matching filename counts). Write a tab-separated map:
    group_id<TAB>pending_dir
    <64-char ID><TAB>/absolute/.../groups/.group-.../pending

The pending directory may disappear when old job exits. Snapshot now while jobs run, hardlinks preserve only fully atomically published final-name NPZ files. Do not link .geometry-* partial files. A missing snapshot is not a failed sample: it must be rebuilt. If provenance cannot be established, leave that group out of the map and rebuild missing group sources. Never adopt arbitrary NPZ files.

## 1. Prepare missing-group source shards

    "$PY" "$SCRIPT" prepare --original "$ROOT" --rescue "$RESCUE" \
      --plan "$PLAN" --snapshot-map "$RESCUE/snapshot-map.tsv" \
      --max-files 8 --target-mib 256 | tee "$RESCUE/prepare.log"

Omit --snapshot-map if no verified mapping. Output final JSON gives exact missing group IDs, already checkpointed sources, snapshot sources, sources_to_decode, number of shards and immutable taskfile path. Check original count and pending count against actual plan. The 9771 old groups are skipped in prepare without CRAM decoding. Snapshot files are only candidates; workers validate CRC, geometry, M5, metadata, source identity and compute required hashes before using them. This still reads source bytes to recover mandatory source hashes, but does not re-decode validated snapshot CRAM.

After snapshot confirmation, operator can choose to stop ONLY the old unfinished build jobs (and prevent old workflow from publishing concurrently). Old job cancellation is not performed by this script. If allowing old tasks to finish, do not publish merge until old producer has ended; avoid duplicate concurrent decoding by coordinating allocation.

## 2. Submit parallel array immediately

Set TASKS to exact taskfile from prepare JSON; set N from wc -l. One shard contains at most 8 independent sources, balanced primarily by CRAM bytes. Start with one CPU/worker per array slot; choose per-job memory from actual largest source RSS (example 4G only after verifying) and explicit allowed total concurrency. Do not use a single 32-core Python loop.

    export TASKS=/.../tasks-<hash>.txt
    N=$(wc -l < "$TASKS")
    mkdir -p "$RESCUE/logs"
    # Example initial allocation only: choose site-approved partition and array limit.
    # 128 concurrent single-CPU slots; raise to 256/512 if observed I/O and quotas permit.
    sbatch --array="0-$((N-1))%128" --cpus-per-task=1 --mem=4G \
      --output="$RESCUE/logs/%A_%a.out" --error="$RESCUE/logs/%A_%a.err" \
      --export=ALL --wrap='"$PY" "$SCRIPT" array --original "$ROOT" --rescue "$RESCUE" --tasks "$TASKS" --workers 1'

If N=0 skip array and gather. Use actual cluster partition/account flags from NHB. On arrays subject to MaxArraySize, split TASKS into immutable numbered task files and submit separately with concurrency apportioned across arrays. Larger individual shard jobs may use --cpus-per-task=2/4 and matching --workers=2/4 with correspondingly increased memory; prefer many independent 1-CPU tasks. Avoid oversubscription. Each source publishes an atomic record immediately. If a shard fails, re-run failed array indexes or re-prepare; valid source checkpoints are skipped. No unbounded retries. Never delete existing records.

One-hour deadline: within first 3–5 minutes measure actual completed source bytes/s, active workers, shared storage I/O and queue delay; estimate ETA from remaining bytes and measured rates, not assumed linear scaling. Allocate more independent slots if throughput scales; if shared storage saturates, increasing workers may make things worse. Prioritize largest shards first; do not wait for all smaller groups to finish. Time left must include manifest verification and final seal.

## 3. Manual merge (two parts)

After the rescue array ends, check failed indexes, actual worker receipts and source checkpoints. First dry gather/validate without writing original:
    "$PY" "$SCRIPT" merge --original "$ROOT" --rescue "$RESCUE" \
      --plan "$PLAN" --index "$INDEX" --report "$RESCUE/merge-check.json"

This validates old and new manifests against original plan (source IDs, samples, source stamp records, group IDs, counts, contract, archive stats), gathers completed rescue groups, and returns 2 if any group is missing. The old published 9771 groups are neither copied nor rescored. Full manifest check may be I/O heavy; measure. Fix incomplete groups by re-running only missing shards. Do not fabricate complete receipts.

Once old producer has stopped and dry check has zero missing:
    "$PY" "$SCRIPT" merge --original "$ROOT" --rescue "$RESCUE" \
      --plan "$PLAN" --index "$INDEX" --report "$RESCUE/merge-publish.json" \
      --publish --old-producer-stopped

This hardlinks only new groups into original root using atomic group directory publication and creates one complete original-format bundle.json; it never overwrites existing groups or a different bundle. Expected group count = original plan count (reported 9796 at 20:33, verify actual). Keep rescue records and logs until query admission and full validation finish. Verify query sees original bundle and no reference rebuild.

## Acceptance / limitations

Before large submission, run isolated synthetic test and one real representative shard, check exact same geometry arrays/IDs, capacities, archive validation, manifest format and successful original bundle admission. Record actual array job IDs, throughput, RSS and I/O, old/reused/snapshot/decoded counts and merge report. No tested production claim: this commit was authored via GitHub without an NHB session. It is an emergency direct Slurm workflow, not yet the general reference Nextflow DAG refactor. Do not introduce Rust extractor output into existing sealed reference identity without exact parity and an explicit migration contract. After emergency, implement permanent source-level DAG and Rust geometry extraction with frozen truth tests.
