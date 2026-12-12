# Historical lossless query results — 2026-11-29

The following describes the parent release a6bb3dc. The current branch adds
compact retention and gzip metadata; see [current contract](COMPACT_QUERY_RESULTS.md).

User authorizes an independent branch and new NHB deployment/test only. Base d25c9d7. Old source and existing outputs remain untouched; no real manifest rerun or GitHub publication.

## Storage interface

New chunk entry defaults --result_storage lossless; legacy remains an explicit comparison mode. The mode is part of query execution identity. Scoring formulas, RNG, draw order, filters, thresholds, int64 values and all small result/audit tables are unchanged.

After scoring, before publishing, the runner gzip-compresses complete NPY byte streams (deterministic mtime=0, no dtype/shape/value conversion). Output file names are original.npy.gz. Failed-query partial outputs are also retained compressed, always with ERROR/NOT_EVALUATED; they never populate the shared coordinate store.

Successful query coordinates edges.npy, window_lengths.npy and windows.tsv are gzip-stored once under outdir/coordinates/<identity>/. Identity binds exact ordered layout names/lengths/md5, exact GCF ID, window policy, bin-count/window-size and coordinate schema. Query-specific layout.json, including missing-header-contig evidence, stays local. A per-query result_storage.json records arrays and a relative locator to the shared pool. Atomic directory publication and exact metadata validation protect concurrent writers; incomplete/mismatched shared entries fail rather than overwrite. Shared storage is scoped to the new outdir, not a global cache. Partial failed query coordinates remain local.

## Readers and export

bin/result_storage.py supports old plain NPY and new gzip NPY. A context manager streams gzip into an owned temporary directory then mmap-loads with allow_pickle=False; closes mappings before deleting temporary files, including exceptions. Temporary root uses the explicit argument or TMPDIR; NHB config must keep it on /disk. The plotting reader uses this context and resolves staged query-directory symlinks before relative coordinate lookup. Saved-method re-evaluation and collector continue consuming unchanged small files. New manifests are validated on reuse/collection; missing artifacts are explicit errors, never negatives.

result_storage.py export --query-dir DIR --output NEW_DIR restores all legacy NPY bytes, windows.tsv and existing small evidence without overwriting anything. Moving a complete outdir keeps relative coordinate links usable. Copying a query alone requires exporting it first. No symlink/directory traversal through unchecked storage names. Export failure removes only its newly owned output.

## Required validation

- Gzip whole-byte roundtrip, exact dtype/shape/array equality; int64 extremes, empty/2D/mate arrays and gzip truncation/corruption fail explicitly.
- Two same-layout queries share one coordinate set; different order/window/GCF/layout identity stays separate; atomic concurrent publication and mismatched/incomplete existing pool fail safely. Failed partial outputs never poison the pool.
- Plain/lossless scoring has byte-identical summary/method/sensitivity/draw/null/audit tables; frozen-vector independent Pearson/Jaccard and saved-method evaluation agree. Read/fragment, low/high, all methods/grid and failure/unscored states retain semantics.
- Plot coverage data and rendered outputs agree; legacy plain input remains readable. Exported files match baseline bytes and preserve query-specific layout evidence.
- Per-query scratch cleanup, failed-query continuation/retry, source/mode identity guards and successful chunk resume remain correct. Native Nextflow strict-v2 diagnostics/stub/chunk-tail/resume on NHB uses only synthetic input and an isolated run.
- Local tests first, commit, new NHB bare+clean checkout with identical SHA, then same-commit tests. Reuse installed runtimes. No edits to old deployment or existing Result/work, no automatic GitHub push.
