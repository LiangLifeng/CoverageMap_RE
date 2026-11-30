# Reference / update: independent parallel reference lifecycle

**Development candidate — run synthetic and actual DSL2 gates before production.**

Base: Codex's latest NHB-fix branch, preserving all existing v1 geometry code and
scientific identities. Replaces the former reference workflow's global per-source
plan and one-process-per-GCF serial build. Update consumes only the target SQLite
and the already published reference geometry directory. No previous plan, work
directory, rescue snapshot or Nextflow -resume is required.

## 1. Mode contract

- reference: build a new reference root. If published groups or bundle already
  exist, fail with instructions to use update.
- update: treat groups/<group_id>/manifest.json plus archives as existing
  scientific artifacts. bundle.json is optional (supports the current partially
  built root). Compare the complete target index to existing content identities;
  only missing/new identity groups produce source shards. An unchanged group's
  original manifest and NPZ files are never rewritten or decoded. An existing
  same-GCF group with changed source identities is a new revision, not the old
  group; the old directory remains unchanged. This candidate rebuilds that
  changed group, not a partial per-source cross-revision delta.
- query: unchanged Rust compact scorer; requires a complete compatible
  bundle.json. Reference/update never changes scoring science.
- Stop any old reference producer before running update against the same root,
  after confirming all previously finished groups are published. This does not
  recover unfinished legacy .group-* contents: the user chose a fresh update,
  not an old-job recovery procedure. Only sealed valid groups are reused.
- Existing geometry policies, source stamp identity, decoder code hashes, NumPy
  and pysam versions must match. Do not weaken these checks to force reuse.
  Missing or corrupt archives of a matching published group cause an explicit
  failure, not silent replacement.

The extraction backend is the frozen pysam/HTSlib geometry implementation;
the latest Rust native query engine is retained but is not a CRAM decoder.
The acceleration here is eliminating serial per-source planning and independent
source shards, not a claim that reference decoding was rewritten in Rust.
Changing the geometry backend requires separate exact array/ID parity and
versioned migration; do not mix unvalidated new geometry with published v1.

## 2. Production DAG and resource classification

    SQLite indexed GCF/count enumeration (DISPATCH)
                 |
        independent inventory batches (INVENTORY)
         /                           \
    validated old receipts        missing-group source shards
         |                           |
         |                   per-GCF known-size GATHER
         |                           |
         +-------- receipt-only SEAL-+

| Process | Lifecycle | CPU / task granularity | I/O and dependency |
|---|---|---|---|
| RAW_REFERENCE_DISPATCH | reference control | 1 CPU; indexed SQL GROUP BY returns GCF/count | one SQLite hash and SQL metadata scan, no source stat, FASTA, CRAM or archive traversal; releases largest GCF batches first |
| RAW_REFERENCE_INVENTORY | reference gate | multiple independent jobs; default 32 GCF / 1024 source rows per batch (large groups individually), 4 I/O threads | exact target rows, parallel source stamps and published archive stats, no old CRAM decode; missing group FASTA/layout once, byte/file-bounded source shards |
| RAW_REFERENCE_SOURCE_SHARD | reference bulk | default 1 CPU, <=8 CRAM or 256 MiB source bytes (one oversized CRAM is indivisible); optional explicit worker processes | frozen geometry extraction, required source SHA256 and archive SHA256; no Python GCF-wide decode loop; isolated generation staging |
| RAW_REFERENCE_GCF_GATHER | reference fan-in | default 4 metadata threads, one known-size GCF | check exact shard/source axes, hardlink NPZ to same-filesystem staging, atomic group directory publication; clean only this group's temporary links |
| RAW_REFERENCE_SEAL | reference publication | 1 CPU; one ready JSON per inventory batch plus one per built GCF | exact full roster/record count conservation, SQLite identity check, no global per-CRAM stat/decode/revalidation; publish bundle atomically |

Inventory batches release build tasks as they finish, without a global
inventory barrier. Group gather uses a known-size groupKey; only final roster
completeness is a global barrier. All expensive validation is distributed.
The final seal reads small receipts and hashes the index once more, then
version-publishes the bundle under a publication lock. Existing group data and
previous bundle versions are preserved. Old running legacy producers do not
honor the new lock; operator must stop them first.

The inventory must still verify metadata for the target source records and
existing archive files: 595k records are not assumed to be unchanged just
because a directory exists. This involves distributed filesystem metadata I/O,
not sequential full scans of CRAM contents. Large groups' metadata checks use
the configured thread count; distinct inventory tasks run concurrently.
No full repeated source/NPZ hashing for already published compatible groups;
their trusted immutable manifests contain hashes and file stamps. Full archive
content integrity audit, if required, is a separate distributed operation.
New source hashing is a separate pass from decoding because the v1 manifest
requires source SHA256. Account for it in measured I/O.

## 3. Immediate NHB invocation

Use the same reference policy and environment as the old completed groups.
Choose independent new work/out paths, stop old reference producers, do NOT
delete or rename reference_geometry/groups. Do not run the old rescue script
or old reference plan for this route.

    git checkout codex/rust-query-engine-nhb-fix-20261130
    git pull --ff-only

    nextflow run raw_query/main.nf -profile slurm,nhb \
      --run_mode update \
      --reference_geometry_dir "$PWD/reference_geometry" \
      --index /home/share/lianglifeng/CoverageMap/Data/Ref_SQL/All_bacteria_virus_595751_index_20261126/cram_index/reference_cram.sqlite \
      --reference_inventory_batch_groups 32 \
      --reference_inventory_batch_records 1024 \
      --reference_inventory_cpus 4 \
      --reference_inventory_max_forks 128 \
      --reference_build_cpus 1 \
      --reference_build_max_forks 256 \
      --reference_shard_files 8 \
      --reference_shard_mib 256 \
      --reference_gather_cpus 4 \
      --reference_gather_max_forks 32 \
      --reference_queue_size 512 \
      --reference_inventory_memory '2 GB' \
      --reference_build_memory '4 GB' \
      --reference_gather_memory '2 GB' \
      --sampling_unit read --m5_policy strict --min_reference_depth 5 \
      --coverage_conda_env "$CONDA_ENV" \
      -work-dir "$PWD/work-update-20261130" \
      --outdir "$PWD/Result_reference_update_20261130"

Run from the original task directory containing reference_geometry, using an
absolute checkout path for raw_query/main.nf if the checkout is elsewhere.
CONDA_ENV must be set to the actual old environment. Example policy values
must be replaced if the original run used other settings. The concurrency
and memory values are explicit initial trial knobs, not validated guarantees;
respect NHB allocation and filesystem throughput. 128 inventory x4 threads,
256 build x1, 32 gather x4 can coexist; total simultaneous CPU demand is
potentially 896 before other jobs. Tune down/up using measured rates.
Slurm queueSize sets an executor submission limit, not a reservation.
If necessary split/tune metadata batch sizes and use site-approved array or
executor settings. Do not allocate multiple cores to a serial source loop;
reference_build_cpus controls actual independent source worker processes.
No automatic resume: each update has a new isolated .updates/<generation>.
A subsequent fresh update can consume any successfully published groups.

## 4. Acceptance / critical-path monitoring

    python -m pytest -q tests/test_raw_reference_update.py
    COVERAGEMAP_TEST_NEXTFLOW="$(command -v nextflow)" \
      python -m pytest -q tests/test_raw_reference_update.py

Required: old partially sealed root (no bundle) and old complete root + new
index both work; old NPZ inode, mtime and manifest bytes unchanged; new groups
match frozen geometry arrays and source identities; empty delta submits zero
source/gather tasks; missing/corrupt source or archive never produces a complete
bundle; prior bundle versions retained; actual DSL2 trace shows independent
inventory and immediate per-group gather. Compare all retained modes and
existing tests; do not claim a test passed before execution.

For NHB: log DISPATCH wall time and actual submitted inventory count; record
time to first build shard, metadata throughput, new source bytes/sec,
CPU/RSS, storage saturation, queue delay and makespan. Inspect actual
source shard count and group IDs: reported 9771 complete/25 remaining is a
snapshot only, recompute the true delta from the live frozen target index.
Final sealed.json reports reused/built/excluded groups, raw/eligible rows,
bundle identity and target group count. Confirm Rust query admission without
reference recomputation. Do not promise an hour without these measurements.

Implementation decisions: no reuse of old unsealed temporary NPZ, no
Nextflow -resume, no silent backend change, no overwrite of previously
published group data. Versioned bundle pointer may be atomically replaced
only after full successful receipt verification. The older manual rescue
entry remains available solely for explicit incident recovery, not used by
reference/update. Current code authored in chat; local/NHB tests and
production performance acceptance are still outstanding.
