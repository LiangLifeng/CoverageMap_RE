# Raw-query chunks and per-query cleanup — 2026-11-28

Result encoding is updated in the independent 1.4.0 branch by
[LOSSLESS_QUERY_RESULTS.md](LOSSLESS_QUERY_RESULTS.md): arrays are lossless gzip,
coordinates shared within the new outdir, with a legacy reader/export. The
scientific content and lifecycle described below remain unchanged.

User requirements: reduce Slurm task count by placing multiple manifest rows in
one process, and clean each query's intermediate files immediately after that
query, without waiting for the whole process. Scientific definitions and inputs
remain unchanged. Based on computed-index/query commit `3290b87`.

## Interface and execution

- `--manifest` retains the original TSV columns and row order. The original
  planner assigns global `q########` IDs before grouping, preserving RNG seeds.
- `--query_chunk_size` is a positive integer, default 100. Consecutive queries
  form chunks, including the final short chunk. Size 1 is supported.
- `--query_cpus` is allocated per chunk. Queries within a chunk run sequentially;
  each child receives the allocated CPU count. `-qs` bounds concurrent chunks.
- `--query_tmp_dir` defaults to `/disk`, must exist and be writable, and has no
  fallback to `/tmp`. Each query owns a fresh `coverage-query-q*-*` directory.
- Each query is a separate Python child. Its temp files and decoded geometry
  cache live inside that query's directory. Child exit releases its arrays;
  a context manager removes only that owned directory before the next child.
- Existing `--geometry_cache_dir` is retained in the planned identity for CLI
  compatibility, but chunk execution always uses a private disposable cache.
  Existing shared caches are never written or deleted by this runner.
- Original CRAM/FNA/FAI inputs remain shared read-only inputs. Dependency files
  are tracked by Nextflow and staged as symlinks, not copied a whole chunk ahead.

## Results, failures and resume

The runner copies each query's final outputs to `outdir/queries/q########` before
cleaning scratch. All original per-query arrays, nulls, methods, threshold grids
and audits remain results; they are not deleted as intermediates. Only the active
query's temporary data remains on node-local scratch, rather than a chunk's final
results. `outdir` must be on shared persistent storage visible to tasks/controller.

An `execution.json` marker is written last. It binds the original planned spec,
thread/stub settings and actual staged Python source content. It is not a hash
scan of biological inputs. A partial copy has no valid marker and cannot become
a scored row. Use a fresh outdir for changed settings/code or changed successful
inputs. Unowned/incomplete results are never silently overwritten.

Each query error retains its explicit ERROR receipt and small failure evidence,
then the next query runs. The chunk returns nonzero after completing its rows
if any query failed; Nextflow ignores it only to finish other chunks and collect
the full original roster. `workflow.failOnIgnore=true` makes the workflow fail.
Missing or mismatched markers produce ERROR/NOT_EVALUATED, never negatives.

On `-resume`, successful chunks use Nextflow caching. A retried failed chunk
reuses only matching successful query results, retries its owned failed results,
and preserves previous failure evidence. Repairing a failed source can change its
identity; an already successful result cannot be overwritten this way. Collection
validates current plan/source identity and always reads committed per-query results
after all chunks terminate, including healthy queries inside failed chunks.

Nextflow chunk processes use `scratch=false` deliberately: the Python runner owns
the **per-query** `/disk` scratch lifecycle. Chunk-wide Nextflow scratch would
retain every query's output until task end, defeating the space requirement.
Other process scratch behavior remains configurable. Inputs/results are never
deleted as part of temp cleanup. SIGKILL or node loss can bypass Python cleanup;
this is not a promise of cleanup after those events.

## Source placement and validation

Permanent NHB code belongs under
`/home/lianglifeng/share/lianglifeng/CoverageMap/Scirpt/nf/`.
Keep source and Git history there, with acceptance work/logs elsewhere in `runs/`.
Do not replace the restored `coverage-map-3290b87` or `coverage-map-2e07fe5` trees.

Acceptance covers unchanged arrays/methods versus single-query scoring, cleanup
before the next query, continuation after an error, no deletion of unrelated
files/shared caches, partial-copy and identity guards, chunk tail, strict-v2 native
execution/stub, failed-query repair, healthy-query reuse and healthy-chunk caching.
NHB checks use synthetic inputs and local executor only. No real manifest run or
Slurm submission is part of this engineering change.
