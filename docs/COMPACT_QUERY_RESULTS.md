# Compact query results

User confirmed score-level review for 100,000 query records: final statistics and
decisions, individual draw scores, reference null values and source identities.
Per-window arrays and full coverage plots/recalculation are not required.

One public parameter `--result_storage compact|lossless` controls retention.
This branch defaults to compact. Both levels compress all scientific result files;
the uncompressed legacy level is removed from the public interface.
Scoring, RNG, sampling, filtering and thresholds must remain identical.

Compact publishes one `queries/qXXXXXXXX/result.json.gz` per query, including
result statistics, method decisions, draw/null records, configured threshold
results, query/reference provenance and a small execution receipt. Common
configuration is stored once as `run_parameters.json.gz` at the output root. No
per-query config/summary JSON file, arrays, coordinates, breadth text, duplicate
TSVs, audit directories or empty log files are published. Error reasons and
nonempty error logs are retained inside the same result. Incomplete/failed queries
remain ERROR/NOT_EVALUATED. Score-level data are not raw reads or window data.

Skip large artifact writes at the producer; do not create then compress/delete
multi-GiB text or arrays. Dense in-memory scoring is unchanged. Small scratch
tables may be used to package evidence and are deleted with per-query scratch.
Compact skips window diagnostics, even if diagnostics=true. Lossless results still
support diagnostics and legacy export.

The batch parameter file is atomically created and checked for exact agreement
before any chunk writes. Query configuration/spec/code/storage identity guards
must reject stale results. One gzip result is atomically committed; malformed,
truncated, missing, wrong-ID or incomplete receipts cannot be reused as success.
Collectors and saved-method evaluation support compact and full modes. Compact
collection publishes summary.tsv.gz, decision_methods.tsv.gz, sensitivity.tsv.gz and
completion.json.gz, once per batch. Do not load all queries' draw data into memory.

Validate exact score/draw/null/method/threshold parity across read/fragment,
low/high, thresholds/methods and failure/unscored cases; frozen-evidence method
replay; no large writes; single-file publication; shared-config conflicts;
corruption/stale IDs; retry/reuse and native Nextflow chunk/tail/stub/resume.
Develop locally, commit, then test an identical clean source on NHB in a new
versioned source directory and synthetic run. Preserve deployed versions and
existing production results; no real manifest launch or GitHub publication.

## Lossless level and compatibility

The lossless level retains full data and shared coordinates, but additionally
gzip-compresses JSON, JSONL, TSV and logs. The per-query storage manifest maps
original small filenames to compressed filenames. Where an existing canonical
TSV gzip already exists with a different schema, its raw counterpart is named
*.tsv.raw.gz. Never double-compress the existing *.gz files. Shared coordinate
metadata is coordinates.json.gz. Reader/export adapters continue accepting old
plain metadata and restore the exact original bytes on explicit export.

Batch run_parameters.json.gz contains common scientific configuration, original
manifest/index paths, code identity, execution threads and retention mode once.
The compact result contains a result section, methods, draws, null, additional
threshold evidence, query/sources and an execution receipt. Configuration-derived
result fields are rehydrated by the reader from batch metadata. Score-level replay
uses no arrays, CRAM decoding or fresh random draws. Empty logs and per-source
process histories are absent in compact mode; errors carry their reason and
nonempty logs inside the result. No claim is made that a 100,000-row scientific
run has executed, or that in-memory scoring has become sparse.

## Usage

Use the new independent entry raw_query/main.nf and a fresh outdir/work. Preserve
the authoritative manifest, index and all scientific arguments. Select only:

```bash
--result_storage compact   # default; score-level evidence only
--result_storage lossless  # complete compressed data, including window arrays
```

Inspect compact data without creating files:

```bash
gzip -dc RESULT/queries/q00000001/result.json.gz | python -m json.tool
gzip -dc RESULT/run_parameters.json.gz | python -m json.tool
```

A query alone is no longer a complete batch: keep run_parameters.json.gz with
the output tree. Compact cannot export full window data or regenerate full
coverage plots. Raw result_storage.py export applies to lossless/old full data.
Nextflow work, versions and pipeline_info remain normal execution metadata.
