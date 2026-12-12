#!/usr/bin/env python3
"""Plan, score and collect one-query raw-CRAM tasks from a metadata SQLite."""
import argparse
import errno
import base64
from collections import defaultdict
from contextlib import ExitStack
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import sqlite3
import shutil
import sys

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
from bin.coverage_core import canonical_reference, read_reference_index, read_reference, window_sums, covered_sums, select_units
from bin.indexed_reference_metrics import bind_metrics, capacities as indexed_capacities
from bin.raw_query_sampling import (query_arms, compatible_reference_ids, select_nearest_units,
                                    high_depth_options, sample_high_query,
                                    prepare_reference_units, select_prepared_units)
from bin.raw_geometry_cache import cached_extract
from bin.raw_reference_replacement import resolve_reference_choices, InsufficientReferenceCapacity
from bin.gcf_windows import GCF_CONCAT, edges_for, coordinate_rows, COORDINATE_COLUMNS
from bin.query_manifest_stats import similarity, aggregate, reference_row_means
from bin.raw_cram_pool import extract_once
from bin.jaccard_breadth import thresholds
from bin.query_decision_methods import parse_methods, validate_options, COLUMNS as METHOD_COLUMNS
from bin.query_manifest import DISTRIBUTION_COLUMNS
from bin.raw_query_outputs import legacy_outputs, unscored_outputs, read_rows
from bin.native_query_engine import NativeScorer, NativeError, admit as admit_native
from bin.native_reference_sampler import candidate_mask
from bin.raw_reference_geometry import ReferenceBundle, contract as geometry_contract, load_reference
from bin.coverage_core import reference_from_layout

VERSION = "1.6.0"
SUMMARY = ("query_id", "Sample", "GCFID", "status", "error", "arm", "manifest_depth",
           "actual_query_depth", "available_count", "eligible_count", "requested_draws",
           "valid_draws", "unique_references", "duplicate_draws", "decoded_reference_files",
           "alpha", "jaccard", "jaccard_p", "jaccard_status", "jaccard_decision",
           "pearson", "pearson_p", "pearson_status", "pearson_decision", "detection_status",
           "sampling_tolerance_bp", "tolerated_undershoot_draws", "tolerated_overshoot_draws",
           "out_of_tolerance_draws", "geometry_cache_hits", "query_read1_bases", "query_read2_bases",
           "insufficient_reference_policy", "replaced_draws", "replacement_attempts",
           "min_reference_depth", "excluded_below_min_reference_depth",
           "excluded_below_query_depth", "available_distinct_samples",
           "high_depth_mode", "high_target_depth", "input_query_depth", "query_target_bases",
           "query_sampling_status", "query_sampling_delta_bases", "query_sampling_selected_ids_sha256")
SUMMARY = tuple(dict.fromkeys((*SUMMARY, *DISTRIBUTION_COLUMNS, "query_exit_code", "result_source")))
DRAWS = ("draw_id", "reference_id", "reference_sample", "reference_path", "status", "error",
         "rng_sha256", "selected_ids_sha256", "selected_units", "selected_reads",
         "actual_bases", "target_bases", "actual_depth", "jaccard", "pearson",
         "intersection", "union", "jaccard_status", "pearson_status",
         "mate_side", "sampling_status", "sampling_delta_bases", "available_bases",
         "tolerance_bp", "tolerance_accepted", "geometry_cache_hit",
         "original_reference_id", "replacement_attempts")


class UnscoredQuery(ValueError):
    def __init__(self, status, reason):
        super().__init__(reason)
        self.status = status


def rng(seed, *parts):
    token = hashlib.sha256(json.dumps([seed, *parts], ensure_ascii=False, separators=(",", ":")).encode()).digest()
    return np.random.default_rng(np.frombuffer(token, dtype="<u4")), token.hex()


def dump(path, value):
    Path(path).write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n")


def finalize_m5_audit(output):
    """Finalize an append-only audit journal in O(total evidence) time."""
    output = Path(output)
    journal = output / "m5_audit.jsonl"
    if not journal.is_file():
        return
    sources = {}
    with journal.open(encoding="utf-8") as handle:
        for line in handle:
            source = json.loads(line)
            sources[(source["source_role"], source["source_path"])] = source
    dump(output / "m5_audit.json", list(sources.values()))


def table(path, columns, rows):
    with Path(path).open("w", newline="") as handle:
        writer = csv.DictWriter(handle, columns, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def stamp(path):
    path = Path(path)
    if not path.is_absolute():
        raise ValueError(f"Require absolute input path: {path}")
    stat = path.stat()
    if not path.is_file() or stat.st_size == 0:
        raise ValueError(f"Require nonempty input file: {path}")
    return dict(size=stat.st_size, mtime_ns=stat.st_mtime_ns)


def check_stamps(spec):
    for path, expected in spec["stamps"].items():
        if stamp(path) != expected:
            raise ValueError(f"Input changed after planning: {path}")


def fai_mapping(path):
    if path is None:
        return {}
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        first = handle.readline()
        handle.seek(0)
        rows = csv.DictReader(handle, delimiter="\t" if "\t" in first else ",")
        headers = rows.fieldnames or []
        fields = ("GCFID", "FaiPath") if {"GCFID", "FaiPath"} <= set(headers) else ("GCF_ID", "GCF_path")
        if not set(fields) <= set(headers):
            raise ValueError("FAI map requires GCFID/FaiPath or GCF_ID/GCF_path")
        result = {}
        for row in rows:
            gcf, fai = row[fields[0]], row[fields[1]]
            if not gcf or not fai or gcf in result:
                raise ValueError("Empty or duplicate GCF in FAI map")
            result[gcf] = fai
        return result


def candidates(connection, query, low, min_reference_depth=5, depth_audit=None):
    """Select distinct source paths; enforce a reference QC floor on both query arms.

    The SQL Depth is source metadata, not decoded aligned depth. Excluded
    sources are never eligible for original draws or capacity replacements.
    """
    rows = connection.execute(
        'SELECT id,Sample,GCFID,CramFilePath,Depth FROM reference_records '
        'WHERE GCFID=? ORDER BY Sample,id', (query["GCFID"],)).fetchall()
    selected, seen, samples = [], set(), set()
    available, below_floor, below_query = 0, 0, 0
    for row in rows:
        row = dict(row)
        depth = float(row["Depth"])
        if not math.isfinite(depth) or depth < 0:
            raise ValueError("Invalid reference CSV Depth")
        path = str(Path(row["CramFilePath"]).resolve())
        if depth <= 0 or row["Sample"] == query["Sample"] or path == str(Path(query["CramPath"]).resolve()):
            continue
        # A CRAM is a source, not a repeated CSV row. Conflicting ownership is rejected.
        if path in seen:
            continue
        seen.add(path)
        available += 1
        samples.add(row["Sample"])
        if depth < min_reference_depth:
            below_floor += 1
            continue
        if low and depth < float(query["Depth"]):
            below_query += 1
            continue
        row["CramFilePath"] = path
        selected.append(row)
    if depth_audit is not None:
        depth_audit.update(
            min_reference_depth=min_reference_depth,
            available_pre_depth_filter=available,
            available_distinct_samples=len(samples),
            excluded_below_min_reference_depth=below_floor,
            excluded_below_query_depth=below_query,
            eligible_after_depth_filter=len(selected),
            eligible_distinct_samples=len({r["Sample"] for r in selected}))
    return available, selected

def plan(args):
    high_mode, high_target = high_depth_options(getattr(args, 'high_depth_mode', 'full'),
                                              getattr(args, 'high_target_depth', None))
    min_reference_depth = float(getattr(args, "min_reference_depth", 5))
    if not math.isfinite(min_reference_depth) or min_reference_depth < 0:
        raise ValueError("min_reference_depth must be finite and nonnegative")
    m5_policy = getattr(args, "m5_policy", "strict")
    if m5_policy not in ("strict", "geometry_only"):
        raise ValueError("m5_policy must be strict or geometry_only")
    parse_methods(getattr(args, "jaccard_methods", "normal"))
    validate_options(args.alpha, getattr(args, "bootstrap_replicates", 1000),
                     getattr(args, "bootstrap_confidence", .95))
    thresholds(args.jaccard_coverage_threshold, getattr(args, "jaccard_coverage_thresholds", None))
    mapping = fai_mapping(args.fai_map)
    config = dict(reference_draws=args.reference_draws, alpha=args.alpha, seed=args.seed,
                  result_storage=getattr(args, "result_storage", "lossless"),
                  input_manifest=str(Path(args.manifest).resolve()), input_index=str(Path(args.index).resolve()),
                  sampling_tolerance_bp=getattr(args, "sampling_tolerance_bp", 150),
                  insufficient_reference_policy=getattr(args, "insufficient_reference_policy", "unscored"),
                  geometry_cache_dir=str(Path(args.geometry_cache_dir).expanduser().resolve()) if getattr(args, "geometry_cache_dir", None) else None,
                  depth_threshold=args.depth_threshold, min_reference_depth=min_reference_depth,
                  high_depth_mode=high_mode, high_target_depth=high_target,
                  m5_policy=m5_policy, bin_count=args.bin_count,
                  window_size=args.window_size, sampling_unit=args.sampling_unit,
                  min_mapq=args.min_mapq, jaccard_coverage_threshold=args.jaccard_coverage_threshold,
                  threads=args.threads, min_samples=args.min_samples,
                  jaccard_methods=getattr(args, "jaccard_methods", "normal"),
                  bootstrap_replicates=getattr(args, "bootstrap_replicates", 1000),
                  bootstrap_confidence=getattr(args, "bootstrap_confidence", .95),
                  jaccard_coverage_thresholds=getattr(args, "jaccard_coverage_thresholds", None),
                  coverage_unit=getattr(args, "coverage_unit", None),
                  coverage_alignment_policy=getattr(args, "coverage_alignment_policy", "primary_only"))
    engine = getattr(args, "query_engine", "python")
    bundle = None
    if engine == "rust":
        if config["result_storage"] != "compact":
            raise ValueError("Rust score engine currently requires compact results; use explicit python baseline for lossless")
        config.update(query_engine="rust", **admit_native(args.native_library, args.native_blas_library,
                      args.native_memory_mib, args.native_scratch_mib, args.threads))
        if not args.reference_geometry_dir:
            raise ValueError("Rust query requires a sealed --reference-geometry-dir; run reference mode first")
        bundle = ReferenceBundle(args.reference_geometry_dir, args.index, geometry_contract(
            config["sampling_unit"], config["min_mapq"], config["coverage_alignment_policy"],
            config["m5_policy"], config["min_reference_depth"]))
        config["reference_geometry_identity"] = bundle.sha
    elif engine != "python":
        raise ValueError("Unsupported query engine")
    if getattr(args, "batch_root", None) is not None:
        from bin.raw_query_chunk import code_identity
        from bin.compact_query_results import shared_parameters
        shared_parameters(args.batch_root, config, code_identity=code_identity(Path(__file__).resolve().parent),
                          threads=args.threads, stub=getattr(args, "batch_stub", False),
                          result_storage=config["result_storage"])
    with Path(args.manifest).open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if (not reader.fieldnames or len(set(reader.fieldnames)) != len(reader.fieldnames)
                or not {"Sample", "GCFID", "Depth", "CramPath"} <= set(reader.fieldnames)):
            raise ValueError("Manifest requires unique Sample,GCFID,Depth,CramPath columns")
        queries = list(reader)
    if not queries:
        raise ValueError("Manifest is empty")
    output = Path(args.output)
    output.mkdir()
    records, roster = [], []
    with sqlite3.connect(Path(args.index).resolve().as_uri() + "?mode=ro", uri=True) as connection:
        connection.row_factory = sqlite3.Row
        schema = connection.execute("SELECT value FROM metadata WHERE key='schema'").fetchone()
        if schema is None or json.loads(schema[0]) != "coverage-raw-cram-index-1":
            raise ValueError("Require coverage-raw-cram-index-1 SQLite")
        has_catalog = connection.execute(
            "SELECT 1 FROM sqlite_master WHERE type='table' AND name='reference_genomes'").fetchone() is not None
        if bundle is not None and not has_catalog:
            raise NativeError("Rust query requires authoritative SQL FASTA/FAI catalog")
        if m5_policy == "geometry_only" and not has_catalog:
            raise ValueError("geometry_only requires SQLite FNA/FAI catalog")
        for number, query in enumerate(queries, 1):
            qid = f"q{number:08d}"
            spec = dict(schema="raw-cram-query-1", query_id=qid, query=query, config=config,
                        references=[], choices=[], stamps={}, reference_errors={}, error="",
                        reference_depth_audit=dict(min_reference_depth=min_reference_depth,
                                                   excluded_below_min_reference_depth=0,
                                                   excluded_below_query_depth=0,
                                                   available_distinct_samples=0))
            dependencies = []
            try:
                if None in query or any(v is None for v in query.values()):
                    raise ValueError("Malformed manifest record")
                if any(not query[k].strip() for k in ("Sample", "GCFID", "Depth", "CramPath")):
                    raise ValueError("Empty required query field")
                depth = float(query["Depth"])
                if not math.isfinite(depth) or depth < 0:
                    raise ValueError("Query Depth must be finite and nonnegative")
                if query.get("Coverage"):
                    unit = config["coverage_unit"]
                    if unit not in ("fraction", "percent"):
                        raise ValueError("Nonempty Coverage requires --coverage-unit fraction|percent")
                    value = float(query["Coverage"])
                    if not math.isfinite(value) or not 0 <= value <= (1 if unit == "fraction" else 100):
                        raise ValueError("Query Coverage outside the declared unit range")
                low = depth <= args.depth_threshold
                spec["arm"] = "low" if low else "high"
                optional = [query[key] for key in ("CraiPath", "BedGraphPath") if query.get(key)]
                for path in dict.fromkeys([query["CramPath"], *optional]):
                    spec["stamps"][path] = stamp(path)
                    dependencies.append(path)
                depth_audit = spec["reference_depth_audit"]
                available, refs = candidates(connection, query, low, min_reference_depth, depth_audit)
                bind_metrics(connection, refs, config)
                spec.update(available_count=available, eligible_count=len(refs))
                if len({r["Sample"] for r in refs}) <= args.min_samples:
                    depth_restricted = (depth_audit["excluded_below_min_reference_depth"] > 0 or
                                        depth_audit["excluded_below_query_depth"] > 0)
                    status = ("INSUFFICIENT_REFERENCE_DEPTH"
                              if depth_restricted and depth_audit["available_distinct_samples"] > args.min_samples
                              else "INSUFFICIENT_REFERENCE_SAMPLES")
                    raise UnscoredQuery(status, "Requires eligible distinct reference samples > min-samples")
                fna = None
                if has_catalog:
                    genome = connection.execute(
                        "SELECT FnaFilePath,FaiFilePath FROM reference_genomes WHERE GCFID=?",
                        (query["GCFID"],)).fetchone()
                    if genome is None or not genome["FnaFilePath"] or not genome["FaiFilePath"]:
                        raise ValueError("GCF lacks a complete SQL FNA/FAI catalog entry")
                    fna, fai = genome["FnaFilePath"], genome["FaiFilePath"]
                else:
                    fai = (mapping.get(query["GCFID"]) if args.fai_map else
                           str(Path(args.fai_dir) / (query["GCFID"] + ".fai")) if args.fai_dir else None)
                    if not fai:
                        raise ValueError("Legacy CRAM-only SQL requires --fai-map or --fai-dir")
                spec["fna"] = str(Path(fna).absolute()) if fna else None
                spec["fai"] = str(Path(fai).absolute())
                generator, token = rng(args.seed, query["GCFID"], query["Sample"], qid, "reference-samples")
                choices = generator.integers(0, len(refs), size=args.reference_draws)
                spec["references"] = (refs if (low or high_mode == 'matched') and config["insufficient_reference_policy"] == "replace"
                                      else [refs[i] for i in sorted(set(int(i) for i in choices))])
                spec["choices"] = [refs[int(i)]["id"] for i in choices]
                spec["source_rng_sha256"] = token
                if bundle is not None:
                    bundle.attach(spec)
                    for ref in spec["references"]:
                        archive = ref["geometry"]["archive"]
                        spec["stamps"][archive] = stamp(archive)
                        dependencies.append(archive)
                    for lib in (config["native_library"], config.get("native_blas")):
                        if lib is not None:
                            spec["stamps"][lib["path"]] = stamp(lib["path"])
                            dependencies.append(lib["path"])
                for genome_file in (spec["fna"], spec["fai"]):
                    if genome_file:
                        spec["stamps"][genome_file] = stamp(genome_file)
                        dependencies.append(genome_file)
                for ref in spec["references"]:
                    path = ref["CramFilePath"]
                    try:
                        spec["stamps"][path] = stamp(path)
                        dependencies.append(path)
                    except (OSError, ValueError) as error:
                        spec["reference_errors"][str(ref["id"])] = str(error)
            except UnscoredQuery as error:
                spec.update(unscored_status=error.status, unscored_reason=str(error))
            except (OSError, ValueError, TypeError) as error:
                spec["error"] = str(error)
            if any(any(c in p for c in "|\n\r\t") for p in dependencies):
                spec["error"] = "Input paths cannot contain pipe, newline or tab"
                dependencies = []
            payload = base64.b64encode(json.dumps(spec, sort_keys=True, ensure_ascii=False).encode()).decode()
            records.append(dict(query_id=qid, payload=payload, inputs="|".join(dict.fromkeys(dependencies))))
            roster.append(dict(query_id=qid, Sample=query.get("Sample", ""), GCFID=query.get("GCFID", ""),
                               manifest_depth=query.get("Depth", ""),
                               query_spec_identity=hashlib.sha256(json.dumps(spec, sort_keys=True, allow_nan=False).encode()).hexdigest()))
        table(output / "tasks.tsv", ("query_id", "payload", "inputs"), records)
        dump(output / "roster.json", roster)
    print(f"Planned {len(records)} queries", flush=True)


def stage_event(stage, **fields):
    path = os.environ.get("COVERAGEMAP_STAGE_EVENTS")
    if path:
        import datetime
        with open(path, "a") as handle:
            handle.write(json.dumps(dict(stage=stage, pid=os.getpid(),
                time=datetime.datetime.now(datetime.timezone.utc).isoformat(), **fields))+"\n")
            handle.flush()
            os.fsync(handle.fileno())


def calculate(spec, output, *, extractor=extract_once):
    with ExitStack() as resources:
        return _calculate(spec, output, resources, extractor=extractor)


def _calculate(spec, output, resources, *, extractor):
    query, config, qid = spec["query"], spec["config"], spec["query_id"]
    high_mode, high_target = high_depth_options(config.get('high_depth_mode', 'full'),
                                              config.get('high_target_depth'))
    matched = spec.get('arm') == 'high' and high_mode == 'matched'
    sampled_references = spec.get('arm') == 'low' or matched
    count = config["reference_draws"]
    retain_full = config.get("result_storage") != "compact"
    native_mode = config.get("query_engine", "python") == "rust"
    if native_mode and retain_full:
        raise ValueError("Rust engine requires compact results")
    native = None
    summary = dict(query_id=qid, Sample=query.get("Sample", ""), GCFID=query.get("GCFID", ""),
                   status="ERROR", error=spec["error"], arm=spec.get("arm", ""),
                   manifest_depth=query.get("Depth", ""), requested_draws=count, valid_draws=0,
                   high_depth_mode=high_mode, high_target_depth=high_target,
                   manifest_coverage=query.get("Coverage", ""),
                   decoded_reference_files=0, alpha=config["alpha"], detection_status="NOT_EVALUATED",
                   available_count=spec.get("available_count", 0), eligible_count=spec.get("eligible_count", 0),
                   min_reference_depth=config.get("min_reference_depth", 5),
                   excluded_below_min_reference_depth=spec.get("reference_depth_audit", {}).get("excluded_below_min_reference_depth", 0),
                   excluded_below_query_depth=spec.get("reference_depth_audit", {}).get("excluded_below_query_depth", 0),
                   available_distinct_samples=spec.get("reference_depth_audit", {}).get("available_distinct_samples", 0))
    if retain_full:
        dump(output / "reference_depth_audit.json", spec.get("reference_depth_audit", {}))
    m5_sources = {}

    def record_m5(source_role, source_id, path, pool=None, cache_hit=None, error=None):
        """Persist per-source M5 evidence, including failing strict extraction."""
        rows = (getattr(error, "m5_audit", []) if error is not None else
                getattr(pool, "m5_audit", []) if pool is not None else [])
        source = dict(source_role=source_role, source_id=source_id,
                      source_path=str(path), policy=config.get("m5_policy", "strict"),
                      status=("ERROR" if error is not None else
                              "NOT_VALIDATED" if not spec.get("fna") else
                              "MISMATCH_ALLOWED" if any(r["status"] in ("MISMATCH", "MISSING_M5") for r in rows)
                              else "PASS"),
                      mismatch_contigs=sum(r["status"] == "MISMATCH" for r in rows),
                      missing_m5_contigs=sum(r["status"] == "MISSING_M5" for r in rows),
                      contigs=rows)
        if cache_hit is not None:
            source["geometry_cache_hit"] = bool(cache_hit)
        if error is not None:
            source["error"] = str(error)
        m5_sources[(source_role, str(path))] = source
        if retain_full:
            with (output / "m5_audit.jsonl").open("a", encoding="utf-8") as handle:
                handle.write(json.dumps(source, ensure_ascii=False, allow_nan=False) + "\n")
        if error is not None:
            finalize_m5_audit(output)

    if retain_full:
        dump(output / "m5_audit.json", [])
    if spec["error"]:
        return summary
    check_stamps(spec)
    if spec.get("unscored_status"):
        summary.update(status=spec["unscored_status"], error=spec["unscored_reason"])
        return summary
    strict = bool(spec.get("fna"))
    if native_mode:
        if not strict or spec.get("reference_bundle_sha256") != config.get("reference_geometry_identity"):
            raise NativeError("Missing or incompatible sealed geometry identity")
        layout = reference_from_layout(spec["reference_layout"])
    else:
        layout = canonical_reference(read_reference(spec["fna"]) if strict else read_reference_index(spec["fai"]))
    if strict and not native_mode:
        indexed = canonical_reference(read_reference_index(spec["fai"]))
        if (layout.names, layout.lengths) != (indexed.names, indexed.lengths):
            raise ValueError("SQL Genome FASTA/FAI contig dictionary mismatch")
    policies = dict(sampling_unit=config["sampling_unit"], min_mapq=config["min_mapq"],
                    coverage_alignment_policy=config.get("coverage_alignment_policy", "primary_only"),
                    strict_reference=strict, m5_policy=config.get("m5_policy", "strict"))
    cache_dir = config.get("geometry_cache_dir") if strict and not native_mode else None

    def reference_pool(ref, mask=0):
        if native_mode:
            return load_reference(ref, layout, pool_factory=lambda coordinates, metadata, genome_len:
                                  native.geometry_pool(coordinates, metadata, genome_len, candidate_mask=mask))
        return cached_extract(ref["CramFilePath"], layout, extractor, cache_dir=cache_dir, **policies)

    stage_event("query_decode")
    try:
        query_pool, layout, missing, query_hit = cached_extract(
            query["CramPath"], layout, extractor, cache_dir=cache_dir, **policies)
    except (OSError, ValueError, OverflowError) as error:
        record_m5("query", qid, query["CramPath"], error=error)
        raise
    record_m5("query", qid, query["CramPath"], query_pool, query_hit)
    summary["geometry_cache_hits"] = int(query_hit)
    edges = edges_for(layout, GCF_CONCAT, count=config["bin_count"], size=config["window_size"])
    lengths = np.diff(edges)
    target = int(query_pool.total_bases)
    query_ids = np.arange(len(query_pool))
    summary['input_query_depth'] = target / layout.length
    sampling_arms = []
    if matched:
        stage_event('query_depth_sampling', target_depth=high_target)
        query_ids, sampling_arms, query_sampling = sample_high_query(
            query_pool, config['sampling_unit'], count, high_target, layout.length,
            config.get('sampling_tolerance_bp', 150),
            lambda name: rng(config['seed'], qid, query['Sample'], query['GCFID'], 'high-query-units', name))
        target = query_sampling['actual_bases']
        summary.update(query_sampling=query_sampling, query_target_bases=query_sampling['target_bases'],
                       query_sampling_status=query_sampling['status'],
                       query_sampling_delta_bases=query_sampling['delta_bases'],
                       query_sampling_selected_ids_sha256=query_sampling['selected_ids_sha256'])
        if not query_sampling['within_tolerance']:
            summary.update(status='INSUFFICIENT_QUERY_DEPTH', detection_status='NOT_EVALUATED',
                           actual_query_depth=target / layout.length,
                           error='Query cannot meet the combined/mate high_target_depth within sampling tolerance')
            finalize_m5_audit(output)
            return summary
    if native_mode:
        capacity = (count if sampled_references else len(set(spec["choices"]))) + 3
        native = resources.enter_context(NativeScorer(edges, config, capacity, Path(output).parent))
        query_profile = native.add(query_pool, query_ids)
        qmass, query_covered, _ = native.stats(query_profile)
        if qmass != target:
            raise NativeError("Query aligned mass mismatch")
        vector = breadth = None
    else:
        vector = window_sums(query_pool, query_ids, edges)
        breadth = covered_sums(query_pool, edges, query_ids)
        query_covered = int(breadth.sum())
    summary.update(actual_query_depth=target / layout.length, error="",
                   actual_query_coverage=query_covered / layout.length,
                   gcf_reference_length=layout.length, windows=len(lengths),
                   requested_bin_count=config["bin_count"], nominal_window_size=config["window_size"],
                   window_policy=GCF_CONCAT, jaccard_coverage_threshold=config["jaccard_coverage_threshold"])
    if retain_full:
        np.save(output / "query_windows.npy", vector, allow_pickle=False)
        np.save(output / "query_covered_bases.npy", breadth, allow_pickle=False)
    # Mate-stratified sampling is activated by the new SQL FNA/FAI catalog.
    # Old CRAM-only catalogs retain their 202e289 sampling/statistics contract.
    if not matched:
        sampling_arms = (query_arms(query_pool, config["sampling_unit"], count)
                         if strict and spec["arm"] == "low" else [])
    if native_mode:
        side_profiles = {a.name: (native.add(query_pool, a.query_ids) if len(sampling_arms) == 2 else query_profile)
                         for a in sampling_arms}
        side_vectors = side_breadths = {}
    else:
        side_vectors = {a.name: window_sums(query_pool, a.query_ids, edges) for a in sampling_arms}
        side_breadths = {a.name: covered_sums(query_pool, edges, a.query_ids) for a in sampling_arms}
    if len(sampling_arms) == 2:
        summary.update(query_read1_bases=sampling_arms[0].target_bases,
                       query_read2_bases=sampling_arms[1].target_bases)
        if retain_full:
            np.save(output / "query_mate_covered_bases.npy",
                    np.stack([side_breadths[a.name] for a in sampling_arms]), allow_pickle=False)
    if retain_full:
        np.save(output / "edges.npy", edges, allow_pickle=False)
        np.save(output / "window_lengths.npy", lengths, allow_pickle=False)
        table(output / "windows.tsv", COORDINATE_COLUMNS,
              coordinate_rows(layout, edges, config["window_size"]))
        dump(output / "layout.json", dict(names=layout.names, lengths=layout.lengths, md5=layout.md5,
                                          missing_query_header_contigs=missing))
    del query_pool
    if target == 0:
        summary.update(status="ZERO_QUERY_DEPTH", error="No eligible aligned query bases")
        finalize_m5_audit(output)
        return summary
    if native_mode:
        matrix = covered = None
        draw_profiles = [None] * count
    else:
        matrix = np.zeros((count, len(lengths)), dtype=np.int64)
        covered = np.zeros_like(matrix)
    references = {ref["id"]: ref for ref in spec["references"]}
    draw_arms = ([arm for arm in sampling_arms for _ in range(arm.slots)]
                 if sampling_arms else [None] * count)
    if len(draw_arms) != count:
        raise AssertionError("Mate arm draw partition differs from reference_draws")
    choices = list(spec["choices"])
    replacements = []
    preflight = {}
    source_policy = config.get('insufficient_reference_policy', 'unscored')
    summary.update(insufficient_reference_policy=source_policy, replaced_draws=0, replacement_attempts=0)
    if source_policy == 'replace' and sampled_references:
        if not strict or (not cache_dir and not native_mode):
            raise ValueError('Replacement requires SQL FASTA catalog and shared geometry cache')
        def capacity(ref, arm):
            refid = ref['id']
            if refid not in preflight:
                if str(refid) in spec['reference_errors']:
                    raise ValueError(spec['reference_errors'][str(refid)])
                if os.path.samefile(query['CramPath'], ref['CramFilePath']):
                    raise ValueError('Reference aliases query source')
                from_sql = indexed_capacities(ref, sampling_arms, spec)
                if from_sql is not None:
                    preflight[refid] = dict(reference_id=refid, cache_hit=None,
                                           capacity_source='sqlite', capacities=from_sql)
                    return from_sql[arm.name]
                if native_mode:
                    capacities = {a.name: tuple(ref["geometry"]["capacities"][a.mate_side]) for a in sampling_arms}
                    preflight[refid] = dict(reference_id=refid, cache_hit=None,
                                           capacity_source='sealed_geometry', capacities=capacities)
                    return capacities[arm.name]
                try:
                    candidate, _, _, hit = reference_pool(ref)
                except (OSError, ValueError, OverflowError) as error:
                    record_m5("reference", refid, ref["CramFilePath"], error=error)
                    raise
                record_m5("reference", refid, ref["CramFilePath"], candidate, hit)
                summary['decoded_reference_files'] += int(not hit)
                summary['geometry_cache_hits'] += int(hit)
                info = dict(reference_id=refid, cache_hit=hit, capacity_source='geometry', capacities={})
                for candidate_arm in sampling_arms:
                    eligible = compatible_reference_ids(candidate, candidate_arm.mate_side)
                    info['capacities'][candidate_arm.name] = (
                        int(candidate.unit_bases[eligible].sum()), len(eligible))
                preflight[refid] = info
                del candidate
            return preflight[refid]['capacities'][arm.name]
        try:
            choices, replacements = resolve_reference_choices(spec, sampling_arms, capacity, rng)
        except InsufficientReferenceCapacity as error:
            replacements = error.events
            if retain_full:
                dump(output/'replacement_audit.json', replacements)
                table(output/'replacement_audit.tsv', tuple(replacements[0]) if replacements else ('draw_id','reason'), replacements)
                dump(output/'replacement_capacity_audit.json', list(preflight.values()))
            summary.update(status='INSUFFICIENT_REFERENCE_CAPACITY', error=str(error))
            finalize_m5_audit(output)
            return summary
        summary.update(replaced_draws=sum(a != b for a,b in zip(spec['choices'], choices)),
                       replacement_attempts=len(replacements))
    if retain_full:
        dump(output/'replacement_audit.json', replacements)
        table(output/'replacement_audit.tsv', tuple(replacements[0]) if replacements else ('draw_id','reason'), replacements)
        dump(output/'replacement_capacity_audit.json', list(preflight.values()))
    replacement_counts = defaultdict(int)
    for event in replacements:
        replacement_counts[event['draw_id']] += 1
    groups, draws = defaultdict(list), []
    for number, refid in enumerate(choices):
        ref = references[refid]
        _, token = rng(config["seed"], qid, query["Sample"], query["GCFID"], "read-units", number)
        draws.append(dict(draw_id=number, reference_id=refid, reference_sample=ref["Sample"],
                          query_id=qid, Sample=query["Sample"], GCFID=query["GCFID"],
                          sampling_unit=config["sampling_unit"],
                          coverage_alignment_policy=config.get("coverage_alignment_policy", "primary_only"),
                          reference_path=ref["CramFilePath"], rng_sha256=token,
                          original_reference_id=spec["choices"][number],
                          replacement_attempts=replacement_counts[number],
                          mate_side=draw_arms[number].mate_side if draw_arms[number] else "both",
                          status="ERROR", error="",
                          target_bases=draw_arms[number].target_bases if draw_arms[number] else target,
                          tolerance_bp=config.get("sampling_tolerance_bp", 150)))
        groups[refid].append(number)
    stage_event("reference_sampling_and_profiles", distinct_references=len(groups))
    decode_records = []
    for refid, slots in groups.items():
        ref, pool = references[refid], None
        candidate_cache = {}
        audit = dict(reference_id=refid, path=ref["CramFilePath"], draw_slots=slots,
                     decode_attempts=0, full_coverage_calculations=0, query_similarity_calculations=0)
        try:
            if str(refid) in spec["reference_errors"]:
                raise ValueError(spec["reference_errors"][str(refid)])
            if os.path.samefile(query["CramPath"], ref["CramFilePath"]):
                raise ValueError("Reference aliases query source")
            native_sampled = (native_mode and sampled_references
                              and all(draw_arms[number] is not None for number in slots))
            mask = candidate_mask(draw_arms[number].mate_side for number in slots) if native_sampled else 0
            pool, layout, omitted, cache_hit = reference_pool(ref, mask)
            record_m5("reference", refid, ref["CramFilePath"], pool, cache_hit)
            audit["decode_attempts"] = int(not cache_hit)
            summary["decoded_reference_files"] += int(not cache_hit)
            summary["geometry_cache_hits"] += int(cache_hit)
            audit.update(units=len(pool), actual_bases=int(pool.total_bases),
                         geometry_cache_hit=cache_hit, missing_header_contigs=omitted)
            full = None
            if not sampled_references:
                full_ids = np.arange(len(pool))
                if native_mode:
                    full = native.add(pool, full_ids)
                    full_score = {}
                else:
                    full = (window_sums(pool, full_ids, edges), covered_sums(pool, edges))
                    full_score = similarity(vector, full[0], covered_x=breadth, covered_y=full[1],
                                            lengths=lengths, threshold=config["jaccard_coverage_threshold"])
                audit["full_coverage_calculations"] = 1
                audit["query_similarity_calculations"] = 1

            if native_sampled:
                # A reference group is already ordered by the frozen draw IDs.
                # Each job receives its original independent NumPy PCG64 state.
                jobs = []
                for number in slots:
                    arm = draw_arms[number]
                    generator, _ = rng(config["seed"], qid, query["Sample"], query["GCFID"],
                                       "read-units", number)
                    jobs.append((number, arm.mate_side, arm.target_bases,
                                 config.get("sampling_tolerance_bp", 150), generator))
                for number, evidence in native.sample_reference(pool, jobs):
                    draw = draws[number]
                    target_bases = int(draw["target_bases"])
                    actual_bases = int(evidence.actual)
                    delta = actual_bases - target_bases
                    accepted = bool(evidence.units) and abs(delta) <= draw["tolerance_bp"]
                    sampling_status = ("NO_ELIGIBLE_UNITS" if not evidence.units else
                                       "EXACT" if delta == 0 else
                                       "OVERSHOOT" if delta > 0 else "UNDERSHOOT")
                    draw.update(geometry_cache_hit=cache_hit,
                                sampling_status=sampling_status,
                                sampling_delta_bases=delta,
                                available_bases=int(evidence.available),
                                tolerance_accepted=accepted)
                    if not evidence.units:
                        draw.update(status="ERROR", error="No eligible reference units for requested mate-side")
                        continue
                    profile = int(evidence.profile)
                    if native.stats(profile)[0] != actual_bases:
                        raise NativeError("Native draw/profile aligned mass mismatch")
                    draw_profiles[number] = profile
                    audit["query_similarity_calculations"] += 1
                    draw.update(status="READY" if accepted else "OUT_OF_TOLERANCE",
                                selected_ids_sha256=bytes(evidence.sha256).hex(),
                                selected_units=int(evidence.units),
                                selected_reads=int(evidence.reads),
                                selected_fragments=int(evidence.fragments),
                                selected_segments=int(evidence.segments),
                                selected_blocks=int(evidence.blocks),
                                overshoot_bases=max(0, delta),
                                target_depth=target_bases/layout.length,
                                actual_bases=actual_bases, actual_depth=actual_bases/layout.length)
            for number in (() if native_sampled else slots):
                draw = draws[number]
                draw['geometry_cache_hit'] = cache_hit
                if full is None:
                    generator, _ = rng(config["seed"], qid, query["Sample"], query["GCFID"], "read-units", number)
                    arm = draw_arms[number]
                    if arm is not None:
                        if arm.mate_side not in candidate_cache:
                            candidate_cache[arm.mate_side] = prepare_reference_units(pool, arm.mate_side)
                        selected = select_prepared_units(
                            pool, candidate_cache[arm.mate_side], generator, arm.target_bases,
                            config.get("sampling_tolerance_bp", 150))
                        ids = selected.indices
                        draw.update(sampling_status=selected.sampling_status,
                                    sampling_delta_bases=selected.delta_bases,
                                    available_bases=selected.available_bases,
                                    tolerance_accepted=selected.within_tolerance)
                        if not len(ids):
                            draw.update(status="ERROR", error="No eligible reference units for requested mate-side")
                            continue
                        if not native_mode:
                            comparison_vector = side_vectors[arm.name]
                            comparison_breadth = side_breadths[arm.name]
                        draw_status = "READY" if selected.within_tolerance else "OUT_OF_TOLERANCE"
                    else:
                        ids = select_units(pool, generator, target_bases=target, depth_sampler="permutation")
                        comparison_vector, comparison_breadth = vector, breadth
                        draw_status = "READY"
                        draw.update(sampling_status="LEGACY", available_bases=int(pool.total_bases),
                                    tolerance_accepted=True)
                    if native_mode:
                        profile = native.add(pool, ids)
                        scores = {}
                    else:
                        data, cov = window_sums(pool, ids, edges), covered_sums(pool, edges, ids)
                        scores = similarity(comparison_vector, data, covered_x=comparison_breadth,
                                            covered_y=cov, lengths=lengths,
                                            threshold=config["jaccard_coverage_threshold"])
                    audit["query_similarity_calculations"] += 1
                    identity = pool.source_unit_ids[ids]
                    draw["selected_ids_sha256"] = hashlib.sha256(identity.astype("<i8").tobytes()).hexdigest()
                else:
                    ids = full_ids
                    if native_mode:
                        profile = full
                    else:
                        data, cov = full
                    scores = full_score
                    draw_status = "READY"
                    draw.update(sampling_status="FULL_REFERENCE", available_bases=int(pool.total_bases),
                                tolerance_accepted=True)
                if native_mode:
                    draw_profiles[number] = profile
                    actual_bases = native.stats(profile)[0]
                else:
                    matrix[number], covered[number] = data, cov
                    actual_bases = int(data.sum())
                draw.update(scores, status=draw_status, selected_units=len(ids),
                            selected_reads=int(pool.unit_read_counts[ids].sum()),
                            selected_fragments=len(np.unique(pool.unit_fragment_ids[ids])),
                            selected_segments=int(pool.unit_segment_counts[ids].sum()),
                            selected_blocks=int((pool.indptr[ids+1] - pool.indptr[ids]).sum()),
                            sampling_delta_bases=actual_bases-int(draw["target_bases"]),
                            overshoot_bases=max(0, actual_bases-int(draw["target_bases"])) if full is None else None,
                            target_depth=int(draw["target_bases"])/layout.length if full is None else None,
                            actual_bases=actual_bases, actual_depth=actual_bases / layout.length)
            audit["status"] = ("READY" if all(draws[i]["status"] == "READY" for i in slots) else "PARTIAL")
        except (OSError, ValueError, OverflowError) as error:
            if ("reference", str(ref["CramFilePath"])) not in m5_sources:
                record_m5("reference", refid, ref["CramFilePath"], error=error)
            audit.update(status="ERROR", error=str(error))
            for number in slots:
                draws[number].update(status="ERROR", error=str(error))
        finally:
            candidate_cache.clear()
            if native_mode and pool is not None:
                pool.close()
            pool = None
        decode_records.append(audit)
    check_stamps(spec)
    summary.update(valid_draws=sum(d["status"] == "READY" for d in draws),
                   tolerated_undershoot_draws=sum(d["status"] == "READY" and
                                                    d.get("sampling_status") == "UNDERSHOOT" for d in draws),
                   tolerated_overshoot_draws=sum(d["status"] == "READY" and
                                                   d.get("sampling_status") == "OVERSHOOT" for d in draws),
                   out_of_tolerance_draws=sum(d["status"] == "OUT_OF_TOLERANCE" for d in draws),
                   sampling_tolerance_bp=config.get("sampling_tolerance_bp", 150),
                   unique_references=len(groups), duplicate_draws=count-len(groups))
    complete = summary["valid_draws"] == count
    if native_mode:
        stage_event("pearson_gram", complete=complete, spool_bytes=native.spool_bytes)
        native.finish(complete)
        stage_event("similarity_and_null")
        query_profiles = [side_profiles[arm.name] if arm is not None else query_profile for arm in draw_arms]
        for i, profile in enumerate(draw_profiles):
            if profile is not None:
                draws[i].update(native.pair(query_profiles[i], profile))
        nulls = native.nulls(draw_profiles) if complete else {}
        summary.update(native_profile_count=len(set(p for p in draw_profiles if p is not None)),
                       native_spool_bytes=native.spool_bytes, query_engine="rust")
        prepared = (native, draw_profiles, query_profiles, query_profile, len(sampling_arms) == 2)
    else:
        nulls = reference_row_means(matrix, config["threads"], covered=covered, lengths=lengths,
                                   threshold=config["jaccard_coverage_threshold"]) if complete else {}
        prepared = None
    # Preserve the v2 distribution mean, population SD, lower normal tail and AND decisions.
    stats = aggregate(draws, nulls, "low", count, stable_tail=True)
    for metric, result in stats.items():
        for source, suffix in (("value", ""), ("mean", "_mean"), ("max", "_max"), ("p", "_p"),
                               ("status", "_status"), ("null_count", "_null_count"),
                               ("null_mean", "_null_mean"), ("null_sd", "_null_sd")):
            summary[metric + suffix] = result[source]
        summary[metric + "_decision"] = ("NOT_EVALUATED" if result["p"] is None else
                                         "PASS" if result["p"] >= config["alpha"] else "FAIL")
    decisions = [summary[k + "_decision"] for k in ("jaccard", "pearson")]
    if "NOT_EVALUATED" not in decisions:
        summary["detection_status"] = "DETECTED" if decisions == ["PASS", "PASS"] else "NOT_DETECTED"
    hard_error = any(d["status"] == "ERROR" for d in draws)
    summary.update(status="COMPLETE" if complete else "ERROR" if hard_error else "COMPLETE_WITH_GAPS",
                   error="" if complete else "Reference draws not all within tolerance or failed; inspect draw audit")
    if retain_full:
        np.save(output / "reference_windows.npy", matrix, allow_pickle=False)
        np.save(output / "reference_covered_bases.npy", covered, allow_pickle=False)
        table(output / "draws.tsv", DRAWS, draws)
        table(output / "null.tsv", ("metric", "left_draw", "value"),
              (dict(metric=k, left_draw=i, value=v) for k, values in nulls.items() for i, v in enumerate(values)))
        dump(output / "statistics.json", stats)
        dump(output / "decode_audit.json", decode_records)
    query_side_covered = (np.stack([side_breadths[a.name] for a in sampling_arms])
                          if not native_mode and len(sampling_arms) == 2 else breadth)
    stage_event("score_evidence")
    legacy_outputs(output, summary, draws, query, vector, matrix, query_side_covered, covered,
                   edges, config, nulls, prepared=prepared)
    if summary["status"] == "COMPLETE" and summary["detection_status"] == "NOT_EVALUATED":
        summary["status"] = "COMPLETE_WITH_GAPS"
    finalize_m5_audit(output)
    return summary


def score(args):
    failure_code=1
    output = Path(args.output)
    output.mkdir()
    spec = json.loads(Path(args.spec).read_text())
    if args.stub:
        summary = dict(query_id=spec["query_id"], Sample=spec["query"].get("Sample", ""),
                       GCFID=spec["query"].get("GCFID", ""), status="STUB",
                       detection_status="NOT_EVALUATED")
    else:
        try:
            summary = calculate(spec, output)
        except (OSError, ValueError, OverflowError, NativeError, MemoryError) as error:
            if isinstance(error,MemoryError):
                failure_code=137
            elif isinstance(error,OSError) and error.errno in (errno.EIO,errno.ESTALE,errno.ETIMEDOUT,errno.EAGAIN,errno.ECONNRESET):
                failure_code=75
            summary = dict(query_id=spec["query_id"], Sample=spec['query'].get('Sample', ''),
                           GCFID=spec['query'].get('GCFID', ''), status="ERROR", error=str(error),
                           detection_status='NOT_EVALUATED')
    finalize_m5_audit(output)
    if not (output / "decision_methods.tsv").exists():
        unscored_outputs(output, summary, spec["config"])
    dump(output / "summary.json", summary)
    table(output / "summary.tsv", SUMMARY, [summary])
    if summary["status"] == "ERROR":
        audit = getattr(args, 'failure_audit_dir', None)
        if audit is not None and spec["config"].get("result_storage") != "compact":
            audit = Path(audit)
            audit.mkdir(parents=True, exist_ok=True)
            for name in ('summary.json', 'summary.tsv', 'draws.tsv', 'decode_audit.json', 'statistics.json', 'replacement_audit.json', 'replacement_audit.tsv', 'replacement_capacity_audit.json', 'reference_depth_audit.json', 'm5_audit.json'):
                source = output / name
                if source.is_file():
                    shutil.copyfile(source, audit / name)
        print(summary.get("error", "Query failed"), file=sys.stderr)
        return failure_code
    return 0


def collect(args):
    methods = parse_methods(getattr(args, "jaccard_methods", "normal"))
    roster = json.loads(Path(args.roster).read_text())
    require_marker = getattr(args, 'require_execution_marker', False)
    if require_marker:
        from bin.raw_query_chunk import code_identity
        expected_code = code_identity(Path(__file__).resolve().parent)
    from bin import compact_query_results as compact
    from bin.result_storage import artifact_path, read_text
    compact_mode = getattr(args, 'result_storage', None) == 'compact'
    rows, compact_tables = [], {}
    committed_codes = {}
    parameters = None
    for query in roster:
        directory = Path(args.results_root) / query["query_id"]
        if (directory / compact.FILE).is_file():
            if parameters is None:
                import gzip
                with gzip.open(directory.parent.parent / compact.PARAMETERS, 'rt') as handle:
                    parameters = json.load(handle)
            evidence = compact.load(directory, parameters=parameters)
            saved = evidence['execution']
            committed = not require_marker or (
                saved.get('schema') == 'raw-query-chunk-result-1'
                and saved.get('spec_identity') == query.get('query_spec_identity')
                and saved.get('code_identity') == expected_code
                and saved.get('stub') == getattr(args, 'chunk_stub', False))
            if committed:
                compact_tables[query['query_id']] = (evidence['methods'], evidence['sensitivity'])
                committed_codes[query['query_id']] = saved['exit_code']
                rows.append(evidence['result'])
                continue
        else:
            summary = artifact_path(directory / "summary.json")
            committed = not compact_mode
            if require_marker and committed:
                marker = artifact_path(directory / 'execution.json')
                saved = json.loads(read_text(marker)) if marker.is_file() else {}
                committed = (saved.get('schema') == 'raw-query-chunk-result-1'
                             and saved.get('spec_identity') == query.get('query_spec_identity')
                             and saved.get('code_identity') == expected_code
                             and saved.get('stub') == getattr(args, 'chunk_stub', False))
            if committed and require_marker and saved.get('result_storage') == 'lossless' and not (
                    artifact_path(directory / 'result_storage.json')).is_file():
                raise ValueError(f'Missing result storage manifest: {directory}')
            if committed and artifact_path(directory / 'result_storage.json').is_file():
                from bin.result_storage import validate_storage
                validate_storage(directory)
            if committed and summary.is_file():
                rows.append(json.loads(read_text(summary)))
                committed_codes[query['query_id']] = saved.get('exit_code', 0) if require_marker else 0
                continue
        rows.append(dict(query, status="ERROR", error="See Nextflow task log/work directory",
                         detection_status="NOT_EVALUATED"))
    output = Path(args.output)
    output.mkdir()
    for row in rows:
        failed = row["status"] in ("TASK_FAILED", "ERROR")
        if failed:
            row.setdefault('detection_status', 'NOT_EVALUATED')
        committed = row['query_id'] in committed_codes
        row.update(query_exit_code=committed_codes.get(row['query_id'], 1),
                   result_source=("ERROR_RECEIPT" if failed else "SCORE") if committed else "NO_RECEIPT")
    table(output / "summary.tsv", SUMMARY, rows)
    if not compact_mode:
        dump(output / "summary.json", rows)
        dump(output / "counts.json", dict(queries=len(rows), missing=sum(r["result_source"] == "NO_RECEIPT" for r in rows)))
    method_rows, sensitivity_rows = [], []
    for row in rows:
        directory = Path(args.results_root) / row["query_id"]
        if row["query_id"] in compact_tables:
            saved_methods, saved_sensitivity = compact_tables[row["query_id"]]
            method_rows.extend(saved_methods)
            sensitivity_rows.extend(saved_sensitivity)
            continue
        saved = artifact_path(directory / "decision_methods.tsv")
        usable = not require_marker or row['result_source'] == 'SCORE'
        method_rows.extend(read_rows(saved) if usable and saved.is_file() else [
            dict(query_id=row["query_id"], Sample=row.get("Sample", ""), GCFID=row.get("GCFID", ""),
                 status=row["status"], method=method, method_status="missing_query_method_result",
                 jaccard_decision="NOT_EVALUATED", pearson_decision="NOT_EVALUATED",
                 detection_status="NOT_EVALUATED") for method in methods])
        saved = artifact_path(directory / "sensitivity.tsv")
        sensitivity_rows.extend(read_rows(saved) if usable and saved.is_file() else [
            dict(row, jaccard_coverage_threshold=tau) for tau in thresholds(
                getattr(args, "jaccard_coverage_threshold", 0),
                getattr(args, "jaccard_coverage_thresholds", None))])
    table(output / "decision_methods.tsv", METHOD_COLUMNS, method_rows)
    table(output / "sensitivity.tsv", SUMMARY, sensitivity_rows)
    errors = [r for r in rows if r["status"] in ("TASK_FAILED", "ERROR")]
    error_ids = {r['query_id'] for r in errors}
    if not compact_mode:
        for name, subset in (
                ("errors", errors),
                ("negative", [r for r in rows if r['query_id'] not in error_ids and r["detection_status"] == "NOT_DETECTED"]),
                ("unscored", [r for r in rows if r['query_id'] not in error_ids and r["detection_status"] == "NOT_EVALUATED"])):
            table(output / (name + ".tsv"), SUMMARY, subset)
    counts = {state: sum(r["detection_status"] == state and r['query_id'] not in error_ids for r in rows)
              for state in ("DETECTED", "NOT_DETECTED", "NOT_EVALUATED")}
    dump(output / "completion.json", dict(
        queries=len(rows), receipts=len(committed_codes), missing_receipts=len(rows)-len(committed_codes),
        failed_receipts=sum(r['result_source']=='ERROR_RECEIPT' for r in rows),
        completion_status="PARTIAL_FAILURE" if errors else "COMPLETE",
        qc_status="EXECUTION_ERRORS" if errors else "HAS_UNRESOLVED" if counts["NOT_EVALUATED"] else "COMPLETE",
        ERROR=len(errors), **counts))
    if getattr(args, "result_storage", None) in ("compact", "lossless"):
        from bin.result_storage import gzip_file
        for path in output.iterdir():
            gzip_file(path, Path(str(path) + ".gz"))
            path.unlink()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--version", action="version", version=VERSION)
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("plan")
    for name in ("manifest", "index", "output"):
        p.add_argument("--" + name, type=Path, required=True)
    group = p.add_mutually_exclusive_group()
    group.add_argument("--fai-map", type=Path)
    group.add_argument("--fai-dir", type=Path)
    p.add_argument("--result-storage", choices=("compact", "lossless"), default="lossless")
    p.add_argument("--batch-root", type=Path)
    p.add_argument("--batch-stub", action="store_true")
    p.add_argument("--query-engine", choices=("rust", "python"), default="python")
    p.add_argument("--reference-geometry-dir", type=Path)
    p.add_argument("--native-library", type=Path)
    p.add_argument("--native-blas-library", type=Path)
    p.add_argument("--native-memory-mib", type=int, default=2048)
    p.add_argument("--native-scratch-mib", type=int, default=32768)
    p.add_argument("--reference-draws", type=int, default=100)
    p.add_argument("--sampling-tolerance-bp", type=int, default=150)
    p.add_argument("--geometry-cache-dir", type=Path)
    p.add_argument("--insufficient-reference-policy", choices=("unscored", "replace"), default="unscored")
    p.add_argument("--alpha", type=float, required=True)
    p.add_argument("--seed", type=int, default=401)
    p.add_argument("--depth-threshold", type=float, default=5)
    p.add_argument("--high-depth-mode", choices=('full', 'matched'), default='full',
                   help='High queries: full comparison (default) or matched query/reference sampling')
    p.add_argument("--high-target-depth", type=float,
                   help='Explicit combined R1+R2 depth for high matched mode; independent of depth-threshold')
    p.add_argument("--min-reference-depth", type=float, default=5)
    p.add_argument("--m5-policy", choices=("strict", "geometry_only"), default="strict")
    group = p.add_mutually_exclusive_group(required=True)
    group.add_argument("--bin-count", type=int)
    group.add_argument("--window-size", type=int)
    p.add_argument("--sampling-unit", choices=("read", "fragment"), default="read")
    p.add_argument("--min-mapq", type=int, default=0)
    p.add_argument("--min-samples", type=int, default=10)
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--jaccard-coverage-threshold", type=float, default=0)
    p.add_argument("--coverage-unit", choices=("fraction", "percent"))
    p.add_argument("--coverage-alignment-policy", choices=("primary_only", "primary_plus_supplementary"),
                   default="primary_only")
    p.add_argument("--bootstrap-replicates", type=int, default=1000)
    p.add_argument("--bootstrap-confidence", type=float, default=.95)
    s = sub.add_parser("score")
    s.add_argument("--spec", type=Path, required=True)
    s.add_argument("--output", type=Path, required=True)
    s.add_argument("--stub", action="store_true")
    s.add_argument("--failure-audit-dir", type=Path)
    c = sub.add_parser("collect")
    c.add_argument("--roster", type=Path, required=True)
    c.add_argument("--results-root", type=Path, required=True)
    c.add_argument("--output", type=Path, required=True)
    c.add_argument('--result-storage', choices=('compact', 'lossless'), default='lossless')
    c.add_argument('--require-execution-marker', action='store_true')
    c.add_argument('--chunk-stub', action='store_true')
    for stage in (p, c):
        stage.add_argument("--jaccard-methods", default="normal")
        stage.add_argument("--jaccard-coverage-thresholds")
    c.add_argument("--jaccard-coverage-threshold", type=float, default=0)
    args = parser.parse_args()
    try:
        if args.command == "plan":
            if (args.reference_draws < 2 or args.sampling_tolerance_bp < 0 or args.min_samples < 0 or args.threads < 1 or args.min_mapq < 0
                    or not math.isfinite(args.alpha) or not 0 < args.alpha < 1
                    or not math.isfinite(args.depth_threshold) or args.depth_threshold < 0
                    or not math.isfinite(args.min_reference_depth) or args.min_reference_depth < 0
                    or not math.isfinite(args.jaccard_coverage_threshold)
                    or not 0 <= args.jaccard_coverage_threshold <= 1
                    or (args.bin_count is not None and args.bin_count < 1)
                    or (args.window_size is not None and args.window_size < 1)):
                raise ValueError("Invalid draw, depth, window, threshold or CPU parameter")
            plan(args)
        elif args.command == "score":
            return score(args)
        else:
            collect(args)
    except MemoryError:
        parser.exit(137, 'ERROR: Memory allocation failed\n')
    except (OSError, ValueError, sqlite3.Error, NativeError) as error:
        if isinstance(error,OSError) and error.errno in (errno.EIO,errno.ESTALE,errno.ETIMEDOUT,errno.EAGAIN,errno.ECONNRESET):
            parser.exit(75, f'ERROR: {error}\n')
        parser.exit(1, f"ERROR: {error}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())

