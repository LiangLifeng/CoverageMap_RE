#!/usr/bin/env python3
"""Emergency scatter/gather of an existing v1 reference plan, with manual sealing.

The original geometry algorithm and scientific identity are unchanged. This module
never cancels jobs, modifies original staging, or decodes an already sealed group.
Use a separate rescue root on the same shared filesystem as the old root.
"""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import re
import shutil
import sys
import tempfile
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
# Prevent hidden NumPy/BLAS thread multiplication in independent workers.
for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[key] = '1'

import numpy as np
from bin import raw_reference_geometry as old
from bin.coverage_core import canonical_reference, read_reference, read_reference_index, layout_metadata, reference_from_layout
from bin.raw_geometry_cache import geometry_key, _read_cache, _write_cache
from bin.raw_cram_pool import extract_once

HEX = re.compile(r'^[a-f0-9]{64}$')
SCHEMA = 'raw-reference-tail-rescue-1'


def load(path):
    return json.loads(Path(path).read_text())


def gid_ok(gid):
    if not HEX.fullmatch(gid):
        raise ValueError(f'Invalid group identity: {gid}')
    return gid


def require_contract(c):
    actual = old.contract(c['sampling_unit'], c['min_mapq'], c['coverage_alignment_policy'],
                          c['m5_policy'], c['min_reference_depth'])
    if actual != c:
        raise ValueError('Original geometry contract differs from this environment/code. Do not mix results.')


def roots(original, rescue):
    original, rescue = Path(original).resolve(strict=True), Path(rescue).resolve()
    if original == rescue or original in rescue.parents or rescue in original.parents:
        raise ValueError('Use a separate rescue directory, not inside the original root')
    rescue.mkdir(parents=True, exist_ok=True)
    if original.stat().st_dev != rescue.stat().st_dev:
        raise ValueError('Rescue and original roots must be on the same filesystem for hardlink/atomic merge')
    return original, rescue


def link_file(source, destination):
    """Link only an immutable, already atomically written final-name NPZ."""
    source, destination = Path(source), Path(destination)
    if source.is_symlink():
        raise ValueError(f'Not a regular input file: {source}')
    if not source.exists():
        raise FileNotFoundError(source)
    if not source.is_file():
        raise ValueError(f'Not a regular input file: {source}')
    destination.parent.mkdir(parents=True, exist_ok=True)
    try:
        os.link(source, destination)
    except FileExistsError:
        if destination.is_symlink() or not os.path.samefile(source, destination):
            raise ValueError(f'Conflicting immutable file: {destination}')


def expected_spec(plan, group, contract):
    gid = gid_ok(group['id'])
    spec = load(plan/f'group-{gid}.json')
    if (old.identity(spec) != gid or spec['schema'] != old.SCHEMA or
            spec['contract'] != contract or spec['gcf'] != group['gcf'] or
            len(spec['sources']) != group['count'] or
            len({r['id'] for r in spec['sources']}) != group['count']):
        raise ValueError(f'Original plan identity/count mismatch: {gid}')
    return spec


def check_group(root, group, contract, spec=None):
    gid = gid_ok(group['id'])
    info, sha = old.validate_group(root, gid)
    if info['gcf'] != group['gcf'] or info['contract'] != contract or len(info['records']) != group['count']:
        raise ValueError(f'Group manifest/contract/count mismatch: {gid}')
    if spec is not None:
        for source in spec['sources']:
            record = info['records'].get(str(source['id']))
            if record is None or record['source'] != source['source'] or record['sample'] != source['sample']:
                raise ValueError(f'Group source identity mismatch: {gid}/{source["id"]}')
    return info, sha


def snapshot(path_map, original, rescue):
    """Explicit provenance map: group_id<TAB>original old task pending directory.

    The operator must obtain each mapping from the original Slurm/Nextflow task,
    not infer a group from arbitrary files. The final-name NPZ in old staging is
    atomically published by _write_cache; .geometry-* temporaries are ignored.
    A hardlink survives cleanup of old TemporaryDirectory. Never cancel before
    confirming the snapshot. Concurrent cleanup can race; missing files are
    explicitly reported and never treated as completed.
    """
    rows = []
    with Path(path_map).open(newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        if reader.fieldnames != ['group_id', 'pending_dir']:
            raise ValueError('Snapshot map must have group_id and pending_dir columns')
        for item in reader:
            gid = gid_ok(item['group_id'])
            source = Path(item['pending_dir']).resolve(strict=True)
            if (source.name != 'pending' or not source.parent.name.startswith('.group-')
                    or source.parent.parent != original/'groups'):
                raise ValueError(f'Not an original group pending directory: {source}')
            dest = rescue/'snapshots'/gid
            dest.mkdir(parents=True, exist_ok=True)
            # Snapshot the provenance before linking any files.
            old.atomic_save(dest/'provenance.json', dict(group_id=gid, pending_dir=str(source)))
            count = races = 0
            for p in source.glob('*.npz'):
                if not HEX.fullmatch(p.stem):
                    continue
                try:
                    link_file(p, dest/p.name)
                    count += 1
                except FileNotFoundError:
                    races += 1
            rows.append(dict(group_id=gid, linked=count, vanished_during_snapshot=races))
    return rows


def prepare(plan, original, rescue, max_files, target_mib, snapshot_map=None):
    """Create byte-balanced shards for missing groups only; preserve group IDs."""
    plan = Path(plan).resolve(strict=True)
    manifest = load(plan/'manifest.json')
    c = manifest['contract']
    require_contract(c)
    if max_files < 1 or target_mib < 1:
        raise ValueError('Shard size limits must be positive')
    if manifest['schema'] != old.SCHEMA:
        raise ValueError('Unsupported original reference plan')
    if len({g['id'] for g in manifest['groups']}) != len(manifest['groups']):
        raise ValueError('Duplicate group ID in plan')
    (rescue/'groups').mkdir(exist_ok=True)
    (rescue/'sources').mkdir(exist_ok=True)
    for d in ('specs', 'shards'):
        (rescue/d).mkdir(exist_ok=True)
    old.atomic_save(rescue/'origin.json', dict(schema=SCHEMA, plan=str(plan), original=str(original),
                                             plan_sha256=old.digest(plan/'manifest.json')))
    if snapshot_map:
        print(json.dumps(dict(snapshot=snapshot(snapshot_map,original,rescue))), flush=True)
    tasks = []
    pending = []
    sealed = []
    reused_rescue_groups = 0
    ready_sources = decoded_sources = snapshot_sources = 0
    for group in manifest['groups']:
        gid = gid_ok(group['id'])
        if (original/'groups'/gid/'manifest.json').is_file():
            # Full manifest/axis verification takes place in manual merge. Do not
            # restat millions of source CRAMs or redo geometry for finished groups.
            sealed.append(gid)
            continue
        if (rescue/'groups'/gid/'manifest.json').is_file():
            reused_rescue_groups += 1
            continue
        spec = expected_spec(plan, group, c)
        old.verify_stamp(spec['fna']); old.verify_stamp(spec['fai'])
        layout = canonical_reference(read_reference(spec['fna']['path']))
        indexed = canonical_reference(read_reference_index(spec['fai']['path']))
        if (layout.names, layout.lengths) != (indexed.names, indexed.lengths):
            raise ValueError(f'FASTA/FAI mismatch: {gid}')
        pol = old.policies(c)
        keys = {}
        for row in spec['sources']:
            old.verify_stamp(row['source'])
            key = geometry_key(row['source']['path'], layout, pol)
            if key in keys and keys[key] != row['source']:
                raise ValueError(f'Conflicting source key: {gid}/{key}')
            keys[key] = row['source']
        info = dict(group_id=gid, gcf=spec['gcf'], contract=c,
                    fna=dict(spec['fna'], sha256=old.digest(spec['fna']['path'])),
                    fai=dict(spec['fai'], sha256=old.digest(spec['fai']['path'])),
                    layout=layout_metadata(layout), source_keys=keys,
                    rows=[dict(id=r['id'], sample=r['sample'],
                               key=geometry_key(r['source']['path'],layout,pol)) for r in spec['sources']])
        old.atomic_save(rescue/'specs'/f'{gid}.json',info)
        pending.append(gid)
        remaining = []
        for key, source in keys.items():
            path = rescue/'sources'/gid/key
            if (path/'record.json').is_file():
                validate_source(path, key, source)
                ready_sources += 1
                continue
            snap = rescue/'snapshots'/gid/f'{key}.npz'
            remaining.append((key, source['size'], snap.is_file()))
            snapshot_sources += int(snap.is_file())
            decoded_sources += int(not snap.is_file())
        # Largest-first deterministic byte-bounded grouping. Each worker commits
        # per CRAM, so interrupted shards need not repeat completed sources.
        current, total = [], 0
        for key, size, _ in sorted(remaining,key=lambda x:(-x[1],x[0])):
            if current and (len(current)>=max_files or total+size>target_mib*1024**2):
                tasks.append((gid,current,total))
                current,total=[],0
            current.append(key);total+=size
        if current:
            tasks.append((gid,current,total))
    tasks.sort(key=lambda t:-t[2])
    # Immutable plan generation; re-preparing after interruption gets a new roster.
    roster = []
    for gid, keys, size in tasks:
        shard = dict(schema=SCHEMA, group_id=gid, keys=keys, source_bytes=size)
        sid = old.identity(shard)
        path = rescue/'shards'/f'{sid}.json'
        old.atomic_save(path,shard)
        roster.append(str(path))
    generation = old.identity(dict(roster=roster, sealed=sealed, pending=pending,
                                   reused_rescue_groups=reused_rescue_groups,
                                   ready=ready_sources, snapshot=snapshot_sources, decode=decoded_sources))
    taskfile = rescue/f'tasks-{generation}.txt'
    if not taskfile.exists():
        with taskfile.open('x') as handle:
            for path in roster:
                handle.write(path+'\n')
    result = dict(schema=SCHEMA, original_groups=len(sealed),
                  reused_rescue_groups=reused_rescue_groups, pending_groups=len(pending),
                  ready_sources=ready_sources, snapshot_sources=snapshot_sources,
                  sources_to_decode=decoded_sources, shards=len(roster), taskfile=str(taskfile),
                  pending=pending)
    old.atomic_save(rescue/f'prepare-{generation}.json',result)
    return result


def validate_source(directory, key, expected):
    info = load(directory/'record.json')
    archive = directory/f'{key}.npz'
    st = archive.stat()
    if (archive.is_symlink() or info['key'] != key or info['source'] != expected or
            info['archive'] != archive.name or st.st_size != info['archive_size'] or
            st.st_mtime_ns != info['archive_mtime_ns']):
        raise ValueError(f'Invalid source checkpoint: {directory}')
    return info


def process_source(rescue, group, key):
    if not HEX.fullmatch(key):
        raise ValueError('Invalid source key')
    gid = group['group_id']
    source = group['source_keys'][key]
    parent = rescue/'sources'/gid
    parent.mkdir(parents=True, exist_ok=True)
    dest = parent/key
    if dest.exists():
        validate_source(dest,key,source)
        return 'reused'
    old.verify_stamp(source)
    layout = reference_from_layout(group['layout'])
    pol = old.policies(group['contract'])
    if geometry_key(source['path'],layout,pol) != key:
        raise ValueError('Source key changed')
    with tempfile.TemporaryDirectory(dir=parent,prefix='.source-') as tmp:
        staging=Path(tmp)/'pending'
        staging.mkdir()
        archive=staging/f'{key}.npz'
        snap=rescue/'snapshots'/gid/archive.name
        provenance=None
        if snap.is_file():
            provenance=load(snap.parent/'provenance.json')
            if provenance['group_id'] != gid:
                raise ValueError('Snapshot provenance mismatch')
            # Parse all arrays, verify shape, mass and mate IDs, M5 and CRC before
            # accepting any old unfinished-group artifact.
            pool, observed, missing = _read_cache(snap,layout)
            if pool.sampling_unit != pol['sampling_unit']:
                raise ValueError('Snapshot sampling unit mismatch')
            if pol['m5_policy']=='strict' and any(r['status'] in ('MISMATCH','MISSING_M5') for r in pool.m5_audit):
                raise ValueError('Snapshot strict M5 mismatch')
            if not pool.m5_audit or list(observed.md5)!=list(layout.md5):
                raise ValueError('Snapshot lacks authoritative M5 evidence')
            link_file(snap,archive)
            origin='snapshot'
        else:
            pool, observed, missing = extract_once(source['path'],layout,**pol)
            _write_cache(archive,pool,observed,missing)
            origin='decoded'
        # Original format requires a source hash. This reads source bytes, but
        # never repeats CRAM decoding for a validated snapshot.
        source_sha=old.digest(source['path'])
        old.verify_stamp(source)
        capacities={}
        for side,label in ((None,'both'),(None,'all'),(1,'read1'),(2,'read2')):
            values=pool.unit_bases if side is None else pool.unit_bases[pool.unit_mate_sides==side]
            capacities[label]=[int(values.sum(dtype=np.int64)),len(values)]
        st=archive.stat()
        record=dict(key=key,source=source,source_sha256=source_sha,archive=archive.name,
                    archive_sha256=old.digest(archive),archive_size=st.st_size,
                    archive_mtime_ns=st.st_mtime_ns,capacities=capacities,
                    origin=origin,provenance=provenance)
        old.save(staging/'record.json',record)
        try:
            os.rename(staging,dest)
        except OSError:
            if not dest.exists():
                raise
            validate_source(dest,key,source)
            return 'reused'
    return origin


def run_shard(rescue, shard):
    job=load(shard)
    gid=gid_ok(job['group_id'])
    if job['schema']!=SCHEMA or not job['keys'] or len(set(job['keys']))!=len(job['keys']):
        raise ValueError('Invalid shard')
    group=load(rescue/'specs'/f'{gid}.json')
    require_contract(group['contract'])
    if group['group_id']!=gid:
        raise ValueError('Wrong group spec')
    counts=defaultdict(int)
    start=time.monotonic()
    for key in job['keys']:
        state=process_source(rescue,group,key)
        counts[state]+=1
        print(json.dumps(dict(group=gid,key=key,state=state,seconds=time.monotonic()-start)),flush=True)
    return dict(counts)


def run_array(rescue, tasks, index, workers):
    rows=Path(tasks).read_text().splitlines()
    if not 0<=index<len(rows):
        raise ValueError('Array index outside task roster')
    if workers<1:
        raise ValueError('Invalid worker count')
    limit=int(os.getenv('SLURM_CPUS_PER_TASK','1'))
    if workers>limit or (hasattr(os,'sched_getaffinity') and workers>len(os.sched_getaffinity(0))):
        raise ValueError('Workers exceed allocated CPUs')
    job=load(rows[index])
    group=load(rescue/'specs'/f'{gid_ok(job["group_id"])}.json')
    require_contract(group['contract'])
    if workers==1:
        return run_shard(rescue,rows[index])
    # Explicit worker pool, independent per-source atomic publication.
    # No nested BLAS threads, no hidden multipliers.
    with ProcessPoolExecutor(max_workers=workers) as executor:
        outcomes=executor.map(process_source, [rescue]*len(job['keys']),
                              [group]*len(job['keys']), job['keys'])
        counts=defaultdict(int)
        for state in outcomes:
            counts[state]+=1
        return dict(counts)


def gather_group(rescue, gid):
    group=load(rescue/'specs'/f'{gid}.json')
    require_contract(group['contract'])
    final=rescue/'groups'/gid
    if final.exists():
        return
    for name in ('fna','fai'):
        old.verify_stamp({k:v for k,v in group[name].items() if k!='sha256'})
    with tempfile.TemporaryDirectory(dir=rescue/'groups',prefix='.gather-') as tmp:
        staging=Path(tmp)/'pending';staging.mkdir()
        records={}
        by_key={}
        for row in group['rows']:
            key=row['key']
            if key not in by_key:
                directory=rescue/'sources'/gid/key
                record=validate_source(directory,key,group['source_keys'][key])
                link_file(directory/record['archive'],staging/record['archive'])
                by_key[key]={k:v for k,v in record.items() if k not in ('key','origin','provenance')}
            records[str(row['id'])]=dict(by_key[key],sample=row['sample'])
        info={k:group[k] for k in ('group_id','gcf','contract','fna','fai','layout')}
        info.update(schema=old.SCHEMA,records=records)
        old.save(staging/'manifest.json',info)
        try:
            os.rename(staging,final)
        except OSError:
            if not final.exists():
                raise
    old.validate_group(rescue,gid)


def merge(plan, original, rescue, index, report, publish=False):
    """Manual merge of old completed and new complete groups. No old overwrite.

    Without --publish, validate and gather only, with no original writes. On
    publish require old producer stopped by operator. A final original bundle
    is atomic and exact against the frozen full manifest, not a partial index.
    """
    plan=Path(plan).resolve(strict=True)
    origin=load(rescue/'origin.json')
    if origin['plan']!=str(plan) or origin['original']!=str(original) or origin['plan_sha256']!=old.digest(plan/'manifest.json'):
        raise ValueError('Original plan/rescue identity mismatch')
    manifest=load(plan/'manifest.json')
    c=manifest['contract'];require_contract(c)
    if old.digest(index)!=manifest['index_sha256']:
        raise ValueError('Original SQLite index changed')
    expected={gid_ok(g['id']):g for g in manifest['groups']}
    if len(expected)!=len(manifest['groups']) or len({g['gcf'] for g in expected.values()})!=len(expected):
        raise ValueError('Duplicate group/GCF in original plan')
    groups={};imports=[];missing=[];old_count=new_count=0
    for gid,group in expected.items():
        spec=expected_spec(plan,group,c)
        if (original/'groups'/gid).is_dir():
            _,sha=check_group(original,group,c,spec)
            old_count+=1
        else:
            if not (rescue/'groups'/gid).is_dir():
                if (rescue/'specs'/f'{gid}.json').is_file():
                    try:
                        gather_group(rescue,gid)
                    except FileNotFoundError:
                        missing.append(gid);continue
                else:
                    missing.append(gid);continue
            _,sha=check_group(rescue,group,c,spec)
            imports.append(gid);new_count+=1
        groups[group['gcf']]=dict(id=gid,manifest_sha256=sha,count=group['count'])
    summary=dict(expected=len(expected),original=old_count,rescued=new_count,missing=missing,
                 complete=not missing, published=False)
    if not missing and publish:
        for gid in imports:
            source=rescue/'groups'/gid
            dest=original/'groups'/gid
            # Keep rescue evidence in place; link into new atomic staging directory.
            with tempfile.TemporaryDirectory(dir=original/'groups',prefix='.rescue-merge-') as tmp:
                pending=Path(tmp)/'pending';pending.mkdir()
                for p in source.iterdir():
                    link_file(p,pending/p.name)
                try:
                    os.rename(pending,dest)
                except OSError:
                    if not dest.exists():
                        raise
            _,sha=check_group(original,expected[gid],c,expected_spec(plan,expected[gid],c))
            groups[expected[gid]['gcf']]['manifest_sha256']=sha
        final=dict(schema=old.SCHEMA,contract=c,index_sha256=manifest['index_sha256'],groups=groups)
        old.atomic_save(original/'bundle.json',final)
        summary.update(published=True,bundle_sha256=old.digest(original/'bundle.json'))
    old.save(report,summary)
    print(json.dumps(summary),flush=True)
    return 0 if not missing else 2


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest='cmd',required=True)
    for cmd in ('prepare','array','merge'):
        p=sub.add_parser(cmd)
        p.add_argument('--original',type=Path,required=True)
        p.add_argument('--rescue',type=Path,required=True)
        if cmd in ('prepare','merge'):
            p.add_argument('--plan',type=Path,required=True)
        if cmd=='prepare':
            p.add_argument('--snapshot-map',type=Path)
            p.add_argument('--max-files',type=int,default=8)
            p.add_argument('--target-mib',type=int,default=256)
        if cmd=='array':
            p.add_argument('--tasks',type=Path,required=True)
            p.add_argument('--index',type=int,default=None)
            p.add_argument('--workers',type=int,default=1)
        if cmd=='merge':
            p.add_argument('--index',type=Path,required=True)
            p.add_argument('--report',type=Path,required=True)
            p.add_argument('--publish',action='store_true')
            p.add_argument('--old-producer-stopped',action='store_true')
    a=parser.parse_args()
    original,rescue=roots(a.original,a.rescue)
    if a.cmd=='prepare':
        print(json.dumps(prepare(a.plan,original,rescue,a.max_files,a.target_mib,a.snapshot_map)),flush=True)
    elif a.cmd=='array':
        index=a.index if a.index is not None else int(os.environ['SLURM_ARRAY_TASK_ID'])
        print(json.dumps(run_array(rescue,a.tasks,index,a.workers)),flush=True)
    else:
        if a.publish and not a.old_producer_stopped:
            parser.error('--publish requires explicit --old-producer-stopped after verifying old producer stopped')
        return merge(a.plan,original,rescue,a.index,a.report,a.publish)
    return 0


if __name__=='__main__':
    raise SystemExit(main())
