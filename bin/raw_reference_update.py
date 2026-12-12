#!/usr/bin/env python3
"""Reference/update lifecycle v2: SQL dispatch, parallel inventory, source shards,
per-GCF publication, receipt-only seal. Existing v1 geometry identity is preserved.

No dependency on previous Nextflow work, -resume, or emergency rescue snapshots.
Each invocation has an isolated staging generation. Only published compatible
groups are eligible for reuse. The decoder is the frozen geometry implementation.
"""
import argparse
import csv
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import sqlite3
import stat
import sys
import tempfile
import time
import uuid
import errno
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor
from concurrent.futures.process import BrokenProcessPool

for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[name]='1'
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
from bin import raw_reference_geometry as frozen
from bin.coverage_core import canonical_reference, read_reference, read_reference_index, layout_metadata, reference_from_layout
from bin.raw_geometry_cache import geometry_key, _write_cache
from bin.raw_cram_pool import extract_once

SCHEMA='reference-update-dag-1'
VERSION='1.1.0'
HEX=re.compile(r'^[a-f0-9]{64}$')


def load(path):
    return json.loads(Path(path).read_text())


def checked_id(value):
    if not isinstance(value,str) or not HEX.fullmatch(value):
        raise ValueError(f'Invalid geometry identity: {value}')
    return value


def sql(index):
    db=sqlite3.connect(Path(index).resolve(strict=True).as_uri()+'?mode=ro',uri=True)
    db.row_factory=sqlite3.Row
    return db


def contract_ok(c):
    observed=frozen.contract(c['sampling_unit'],c['min_mapq'],c['coverage_alignment_policy'],
                             c['m5_policy'],c['min_reference_depth'])
    if c!=observed:
        raise ValueError('Frozen geometry contract/environment differs; cannot reuse or publish')


def check_context(context):
    if context['schema']!=SCHEMA:
        raise ValueError('Invalid update generation')
    contract_ok(context['contract'])
    frozen.verify_stamp(context['index'])


def cpu_limit(threads):
    if threads<1:
        raise ValueError('Worker count must be positive')
    if os.getenv('SLURM_CPUS_PER_TASK') and threads>int(os.environ['SLURM_CPUS_PER_TASK']):
        raise ValueError('Workers exceed SLURM allocation')
    if hasattr(os,'sched_getaffinity') and threads>len(os.sched_getaffinity(0)):
        raise ValueError('Workers exceed CPU affinity')


def write_tsv(path, columns, rows):
    with Path(path).open('x',newline='') as out:
        writer=csv.DictWriter(out,fieldnames=columns,delimiter='\t',lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path):
    with Path(path).open(newline='') as handle:
        return list(csv.DictReader(handle,delimiter='\t'))


def manifest_bytes(path):
    raw=Path(path).read_bytes()
    return json.loads(raw),hashlib.sha256(raw).hexdigest()


def dispatch(index, root, output, mode, c, batch_groups, batch_records):
    """One compact indexed SQL GROUP BY. No per-source stat, FASTA, CRAM or NPZ access."""
    if mode not in ('reference','update') or min(batch_groups,batch_records)<1:
        raise ValueError('Invalid reference mode/dispatch size')
    if not math.isfinite(c['min_reference_depth']) or c['min_reference_depth']<0 or c['min_mapq']<0:
        raise ValueError('Invalid reference geometry policy')
    root=Path(root).resolve()
    if mode=='update' and not (root/'groups').is_dir():
        raise ValueError('Update requires an existing reference_geometry/groups directory (bundle.json may be absent)')
    root.mkdir(parents=True,exist_ok=True)
    groups=root/'groups'
    groups.mkdir(exist_ok=True)
    if mode=='reference' and ((root/'bundle.json').exists() or any(HEX.fullmatch(p.name) for p in groups.iterdir())):
        raise ValueError('Existing published groups: use --run_mode update, not reference')
    previous=None
    prior_groups={}
    if (root/'bundle.json').exists():
        prior,previous=manifest_bytes(root/'bundle.json')
        if prior['schema']!=frozen.SCHEMA or prior['contract']!=c:
            raise ValueError('Existing bundle has incompatible scientific geometry contract')
        prior_groups=prior['groups']
    index_stamp=frozen.stamp(index)
    index_sha=frozen.digest(index)
    with sql(index) as db:
        row=db.execute("SELECT value FROM metadata WHERE key='schema'").fetchone()
        if row is None or json.loads(row[0])!='coverage-raw-cram-index-1':
            raise ValueError('Require raw CRAM SQLite index')
        if not db.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='reference_genomes'").fetchone():
            raise ValueError('Authoritative SQL FASTA/FAI catalog is required')
        # Use the existing reference_gcf_sample index. Do not materialize all rows.
        roster=[dict(gcf=r[0],raw_count=int(r[1])) for r in db.execute(
            'SELECT GCFID,COUNT(*) FROM reference_records GROUP BY GCFID')]
    frozen.verify_stamp(index_stamp)
    if not roster:
        raise ValueError('Empty reference index')
    if any(not isinstance(r['gcf'],str) or not r['gcf'] or r['raw_count']<1 for r in roster):
        raise ValueError('Invalid GCF roster')
    generation=uuid.uuid4().hex
    stage=root/'.updates'/generation
    stage.mkdir(parents=True)
    output=Path(output).resolve()
    output.mkdir()
    context=dict(schema=SCHEMA,generation=generation,stage=str(stage),root=str(root),
                 mode=mode,contract=c,index=index_stamp,index_sha256=index_sha,
                 previous_bundle_sha256=previous)
    frozen.save(output/'context.json',context)
    frozen.save(output/'roster.json',dict(schema=SCHEMA,generation=generation,groups=roster))
    # Large GCFs are released first. Small groups are batched by metadata row cost.
    batches=[]; current=[]; n=0
    for entry in sorted(roster,key=lambda x:(-x['raw_count'],x['gcf'])):
        if current and (len(current)>=batch_groups or n+entry['raw_count']>batch_records):
            batches.append(current);current=[];n=0
        current.append(entry);n+=entry['raw_count']
    if current:
        batches.append(current)
    jobs=[]
    for i,batch in enumerate(batches):
        bid=f'b{i:06d}'
        p=output/f'{bid}.json'
        frozen.save(p,dict(schema=SCHEMA,generation=generation,batch=bid,
                            groups=[dict(r,prior=prior_groups.get(r['gcf'])) for r in batch]))
        jobs.append(dict(batch=bid,spec=str(p),context=str(output/'context.json')))
    write_tsv(output/'jobs.tsv',('batch','spec','context'),jobs)
    print(json.dumps(dict(stage='dispatch',generation=generation,groups=len(roster),
                          source_rows=sum(r['raw_count'] for r in roster),batches=len(batches))),flush=True)


def archive_ok(directory, row):
    name=row['archive']
    if not isinstance(name,str) or not name.endswith('.npz') or not HEX.fullmatch(name[:-4]):
        raise ValueError(f'Invalid archive name: {name}')
    path=directory/name
    st=path.stat()
    if (path.is_symlink() or not stat.S_ISREG(st.st_mode) or st.st_size!=row['archive_size']
            or st.st_mtime_ns!=row['archive_mtime_ns']):
        raise ValueError(f'Published archive changed: {path}')
    if not HEX.fullmatch(row['archive_sha256']) or not HEX.fullmatch(row['source_sha256']):
        raise ValueError(f'Invalid content digest: {path}')


def validate_group(root,spec,pool,expected_sha=None):
    gid=frozen.identity(spec)
    directory=root/'groups'/gid
    if directory.is_symlink():
        raise ValueError(f'Symlink group not supported: {directory}')
    manifest,sha=manifest_bytes(directory/'manifest.json')
    if expected_sha is not None and sha!=expected_sha:
        raise ValueError(f'Published manifest changed: {gid}')
    if (manifest['schema']!=frozen.SCHEMA or manifest['group_id']!=gid
            or manifest['gcf']!=spec['gcf'] or manifest['contract']!=spec['contract']
            or set(manifest['records'])!={str(r['id']) for r in spec['sources']}):
        raise ValueError(f'Existing group axis/contract mismatch: {gid}')
    for label in ('fna','fai'):
        info=manifest[label]
        if {k:v for k,v in info.items() if k!='sha256'}!=spec[label] or not HEX.fullmatch(info['sha256']):
            raise ValueError(f'Existing group reference identity mismatch: {gid}/{label}')
    reference_from_layout(manifest['layout'])
    by_archive={}
    for row in spec['sources']:
        record=manifest['records'][str(row['id'])]
        if record['source']!=row['source'] or record['sample']!=row['sample']:
            raise ValueError(f'Existing group source identity mismatch: {gid}/{row["id"]}')
        old=by_archive.setdefault(record['archive'],record)
        if any(old[k]!=record[k] for k in ('source','source_sha256','archive_sha256','archive_size','archive_mtime_ns','capacities')):
            raise ValueError(f'Conflicting archive metadata: {gid}')
    list(pool.map(lambda r:archive_ok(directory,r),by_archive.values()))
    return sha


def receipt(context,gcf,raw_count,eligible,kind,gid=None,sha=None):
    return dict(schema=SCHEMA,generation=context['generation'],gcf=gcf,raw_count=raw_count,
                count=eligible,state=kind,id=gid,manifest_sha256=sha)


def make_shards(keys, max_files, target_bytes):
    current=[]; size=0; result=[]
    for key,source in sorted(keys.items(),key=lambda p:(-p[1]['size'],p[0])):
        n=source['size']
        if current and (len(current)>=max_files or size+n>target_bytes):
            result.append(current);current=[];size=0
        current.append(key);size+=n
    if current:
        result.append(current)
    return result


def inventory(index, batch_path, context_path, output, workers, max_files, target_mib):
    """Parallel filesystem admission; each batch immediately releases its own build shards."""
    cpu_limit(workers)
    if min(max_files,target_mib)<1:
        raise ValueError('Invalid shard size')
    context=load(context_path);check_context(context)
    if frozen.stamp(index)!=context['index']:
        raise ValueError('Inventory index mismatch')
    batch=load(batch_path)
    if batch['schema']!=SCHEMA or batch['generation']!=context['generation']:
        raise ValueError('Invalid inventory batch')
    c=context['contract'];root=Path(context['root']);pol=frozen.policies(c)
    output=Path(output).resolve();output.mkdir()
    jobs=[];ready=[]
    with sql(index) as db,ThreadPoolExecutor(max_workers=workers) as pool:
        for entry in batch['groups']:
            gcf=entry['gcf']
            records=list(db.execute('SELECT r.id,r.Sample,r.GCFID,r.CramFilePath,r.Depth,g.FnaFilePath,g.FaiFilePath '
                'FROM reference_records r LEFT JOIN reference_genomes g ON r.GCFID=g.GCFID '
                'WHERE r.GCFID=? ORDER BY r.id',(gcf,)))
            if len(records)!=entry['raw_count']:
                raise ValueError(f'SQL row count changed: {gcf}')
            eligible=[]
            for r in records:
                depth=float(r['Depth'])
                if not math.isfinite(depth) or depth<0:
                    raise ValueError(f'Invalid reference depth: {gcf}/{r["id"]}')
                if depth>0 and depth>=c['min_reference_depth']:
                    eligible.append(r)
            if not eligible:
                row=receipt(context,gcf,len(records),0,'excluded')
            else:
                # Resolve/stamp source paths with bounded I/O threads, not in dispatch.
                first=eligible[0]
                fna,fai=pool.map(frozen.stamp,(first['FnaFilePath'],first['FaiFilePath']))
                stamps=list(pool.map(frozen.stamp,(r['CramFilePath'] for r in eligible)))
                sources=[dict(id=r['id'],sample=r['Sample'],source=s) for r,s in zip(eligible,stamps)]
                spec=dict(schema=frozen.SCHEMA,gcf=gcf,contract=c,fna=fna,fai=fai,sources=sources)
                gid=frozen.identity(spec)
                prior=entry.get('prior')
                target=root/'groups'/gid
                if target.exists():
                    expected_sha=prior['manifest_sha256'] if prior and prior['id']==gid else None
                    sha=validate_group(root,spec,pool,expected_sha)
                    row=receipt(context,gcf,len(records),len(sources),'reused',gid,sha)
                else:
                    if prior and prior['id']==gid:
                        # A published manifest points to a missing group; do not silently rebuild corruption.
                        raise ValueError(f'Prior bundle references missing published group: {gcf}/{gid}')
                    # Only missing/new identity groups read FASTA and derive source geometry keys.
                    layout=canonical_reference(read_reference(fna['path']))
                    indexed=canonical_reference(read_reference_index(fai['path']))
                    if (layout.names,layout.lengths)!=(indexed.names,indexed.lengths):
                        raise ValueError(f'FASTA/FAI dictionary mismatch: {gcf}')
                    # Key construction consumes the already frozen stamp; no second source stat pass.
                    def key_for(source):
                        return frozen.identity(dict(schema=frozen.CACHE_SCHEMA,source=source['path'],
                            size=source['size'],mtime_ns=source['mtime_ns'],inode=source['inode'],
                            genome=dict(names=layout.names,lengths=layout.lengths,md5=layout.md5,
                                        sort_policy=layout.sort_policy),policies=pol))
                    keys={}
                    rows=[]
                    for r in sources:
                        key=key_for(r['source'])
                        if keys.setdefault(key,r['source'])!=r['source']:
                            raise ValueError('Conflicting source key')
                        rows.append(dict(id=r['id'],sample=r['sample'],key=key))
                    shards=make_shards(keys,max_files,target_mib*1024**2)
                    plan=dict(schema=SCHEMA,generation=context['generation'],group_id=gid,spec=spec,
                              raw_count=len(records),layout=layout_metadata(layout),
                              fna=dict(fna,sha256=frozen.digest(fna['path'])),
                              fai=dict(fai,sha256=frozen.digest(fai['path'])),
                              source_keys=keys,rows=rows,shards=shards)
                    frozen.verify_stamp(fna);frozen.verify_stamp(fai)
                    p=output/f'group-{gid}.json';frozen.save(p,plan)
                    for i,selected in enumerate(shards):
                        shard=output/f'shard-{gid}-{i:06d}.json'
                        frozen.save(shard,dict(schema=SCHEMA,generation=context['generation'],
                                               group_id=gid,shard=i,keys=selected))
                        jobs.append(dict(gid=gid,nshards=len(shards),shard_id=i,group=str(p),
                                         shard=str(shard),context=str(Path(context_path).resolve())))
                    print(json.dumps(dict(stage='inventory',gcf=gcf,state='build',
                                          rows=len(sources),shards=len(shards))),flush=True)
                    continue
            ready.append(row)
    frozen.verify_stamp(context['index'])
    write_tsv(output/'tasks.tsv',('gid','nshards','shard_id','group','shard','context'),jobs)
    frozen.save(output/'ready.json',ready)
    print(json.dumps(dict(stage='inventory',batch=batch['batch'],ready=len(ready),shards=len(jobs))),flush=True)


def source_one(source, key, layout, policies, directory):
    """Frozen decoder + exact original source and archive contract. One source per worker."""
    frozen.verify_stamp(source)
    if geometry_key(source['path'],layout,policies)!=key:
        raise ValueError('Source geometry key mismatch')
    sha=frozen.digest(source['path'])
    pool,observed,missing=extract_once(source['path'],layout,**policies)
    frozen.verify_stamp(source)
    archive=directory/(key+'.npz')
    _write_cache(archive,pool,observed,missing)
    caps={}
    for side,label in ((None,'both'),(None,'all'),(1,'read1'),(2,'read2')):
        values=pool.unit_bases if side is None else pool.unit_bases[pool.unit_mate_sides==side]
        caps[label]=[int(values.sum(dtype=np.int64)),len(values)]
    st=archive.stat()
    row=dict(source=source,source_sha256=sha,archive=archive.name,archive_sha256=frozen.digest(archive),
             archive_size=st.st_size,archive_mtime_ns=st.st_mtime_ns,capacities=caps)
    print(json.dumps(dict(stage='source',key=key,bytes=source['size'])),flush=True)
    return key,row


def build_shard(group_path, shard_path, context_path, output, workers):
    cpu_limit(workers)
    context=load(context_path);check_context(context)
    group=load(group_path);shard=load(shard_path)
    gid=checked_id(group['group_id']);i=shard['shard']
    if (group['schema']!=SCHEMA or shard['schema']!=SCHEMA
            or group['generation']!=context['generation'] or shard['generation']!=context['generation']
            or group['spec']['contract']!=context['contract'] or frozen.identity(group['spec'])!=gid
            or shard['group_id']!=gid or not 0<=i<len(group['shards'])
            or shard['keys']!=group['shards'][i] or not shard['keys']):
        raise ValueError('Shard/group/generation identity mismatch')
    layout=reference_from_layout(group['layout']);pol=frozen.policies(context['contract'])
    parent=Path(context['stage'])/'shards'/gid
    parent.mkdir(parents=True,exist_ok=True)
    target=parent/f'{i:06d}'
    if target.is_symlink():
        raise ValueError('Existing shard must not be a symlink')
    if target.exists():
        info,sha=manifest_bytes(target/'manifest.json')
        if (info['schema']!=SCHEMA or info['generation']!=context['generation']
                or info['group_id']!=gid or info['shard']!=i
                or set(info['records'])!=set(shard['keys'])):
            raise ValueError('Existing shard identity mismatch')
        for key,row in info['records'].items():
            if row['source']!=group['source_keys'][key] or row['archive']!=key+'.npz':
                raise ValueError('Existing shard source mismatch')
            frozen.verify_stamp(row['source'])
            archive_ok(target,row)
            if frozen.digest(target/row['archive'])!=row['archive_sha256']:
                raise ValueError('Existing shard archive content changed')
        frozen.atomic_save(output,dict(schema=SCHEMA,generation=context['generation'],group_id=gid,
                                      shard=i,manifest_sha256=sha))
        return
    with tempfile.TemporaryDirectory(dir=parent,prefix='.shard-') as tmp:
        staging=Path(tmp)/'pending';staging.mkdir()
        keys=shard['keys']
        if workers==1:
            records=dict(source_one(group['source_keys'][k],k,layout,pol,staging) for k in keys)
        else:
            with ProcessPoolExecutor(max_workers=min(workers,len(keys))) as pool:
                records=dict(pool.map(source_one,[group['source_keys'][k] for k in keys],keys,
                                      [layout]*len(keys),[pol]*len(keys),[staging]*len(keys)))
        info=dict(schema=SCHEMA,generation=context['generation'],group_id=gid,shard=i,records=records)
        frozen.save(staging/'manifest.json',info)
        os.rename(staging,target)
    frozen.atomic_save(output,dict(schema=SCHEMA,generation=context['generation'],group_id=gid,shard=i,
                            manifest_sha256=frozen.digest(target/'manifest.json')))


def gather(group_path, context_path, receipts, output, workers):
    """Known-size fan-in per GCF; other groups do not block publication."""
    cpu_limit(workers)
    context=load(context_path);check_context(context)
    group=load(group_path);spec=group['spec'];gid=checked_id(group['group_id'])
    if (group['schema']!=SCHEMA or group['generation']!=context['generation']
            or spec['contract']!=context['contract'] or frozen.identity(spec)!=gid):
        raise ValueError('Invalid gather group identity')
    observed={}
    for path in receipts:
        row=load(path)
        if (row['schema']!=SCHEMA or row['generation']!=context['generation'] or row['group_id']!=gid
                or row['shard'] in observed):
            raise ValueError('Unexpected/duplicate shard receipt')
        observed[row['shard']]=row
    if set(observed)!=set(range(len(group['shards']))):
        raise ValueError('Incomplete shard axis')
    root=Path(context['root']);target=root/'groups'/gid
    for label in ('fna','fai'):
        frozen.verify_stamp(spec[label])
    if target.exists():
        with ThreadPoolExecutor(max_workers=workers) as pool:
            sha=validate_group(root,spec,pool)
        frozen.atomic_save(output,receipt(context,spec['gcf'],group['raw_count'],len(spec['sources']),'built',gid,sha))
        return
    by_key={}
    archive_paths={}
    for i,keys in enumerate(group['shards']):
        directory=Path(context['stage'])/'shards'/gid/f'{i:06d}'
        info,sha=manifest_bytes(directory/'manifest.json')
        if (sha!=observed[i]['manifest_sha256'] or info['schema']!=SCHEMA
                or info['generation']!=context['generation'] or info['group_id']!=gid or info['shard']!=i
                or set(info['records'])!=set(keys)):
            raise ValueError('Invalid shard manifest')
        for key,row in info['records'].items():
            if key in by_key or row['source']!=group['source_keys'][key] or row['archive']!=key+'.npz':
                raise ValueError('Wrong/duplicate shard source')
            by_key[key]=row;archive_paths[key]=directory/row['archive']
    if set(by_key)!=set(group['source_keys']):
        raise ValueError('Incomplete source geometry axis')
    records={str(r['id']):dict(by_key[r['key']],sample=r['sample']) for r in group['rows']}
    if set(records)!={str(r['id']) for r in spec['sources']}:
        raise ValueError('Incomplete original reference record axis')
    with ThreadPoolExecutor(max_workers=workers) as pool:
        if not target.exists():
            with tempfile.TemporaryDirectory(dir=root/'groups',prefix='.update-group-') as tmp:
                staging=Path(tmp)/'pending';staging.mkdir()
                def publish_key(key):
                    p=archive_paths[key]
                    archive_ok(p.parent,by_key[key])
                    os.link(p,staging/p.name)
                list(pool.map(publish_key,by_key))
                info=dict(schema=frozen.SCHEMA,group_id=gid,gcf=spec['gcf'],contract=spec['contract'],
                          fna=group['fna'],fai=group['fai'],layout=group['layout'],records=records)
                frozen.save(staging/'manifest.json',info)
                try:
                    os.rename(staging,target)
                except OSError:
                    if not target.is_dir():
                        raise
        # Parallel verification, not repeated at global seal.
        sha=validate_group(root,spec,pool)
    frozen.atomic_save(output,receipt(context,spec['gcf'],group['raw_count'],len(records),'built',gid,sha))
    # The group is durably published; remove only this group's temporary links,
    # in its own gather task rather than a serial full-database cleanup.
    try:
        shutil.rmtree(Path(context['stage'])/'shards'/gid)
    except OSError as error:
        print(f'WARNING: published group retained temporary links: {error}',file=sys.stderr)
    print(json.dumps(dict(stage='gather',gcf=spec['gcf'],sources=len(records))),flush=True)


def seal(context_path, roster_path, receipts, output):
    """Receipt-only global barrier. No per-CRAM filesystem or decode operations."""
    context=load(context_path);check_context(context)
    root=Path(context['root'])
    roster=load(roster_path)
    if roster['schema']!=SCHEMA or roster['generation']!=context['generation']:
        raise ValueError('Invalid target roster generation')
    expected={r['gcf']:r['raw_count'] for r in roster['groups']}
    if len(expected)!=len(roster['groups']):
        raise ValueError('Duplicate target GCF')
    observed={}
    groups={};counts={'reused':0,'built':0,'excluded':0};eligible=0
    def rows():
        for p in receipts:
            item=load(p)
            yield from item if isinstance(item,list) else [item]
    for row in rows():
        gcf=row['gcf']
        if (row['schema']!=SCHEMA or row['generation']!=context['generation']
                or gcf in observed or gcf not in expected or row['raw_count']!=expected[gcf]
                or row['state'] not in counts or not 0<=row['count']<=row['raw_count']):
            raise ValueError('Invalid/duplicate inventory or gather receipt')
        observed[gcf]=row;counts[row['state']]+=1;eligible+=row['count']
        if row['state']=='excluded':
            if row['count']!=0 or row['id'] is not None or row['manifest_sha256'] is not None:
                raise ValueError('Invalid excluded group')
        else:
            if row['count']<1:
                raise ValueError('Empty published group')
            groups[gcf]=dict(id=checked_id(row['id']),manifest_sha256=checked_id(row['manifest_sha256']),count=row['count'])
    if set(observed)!=set(expected) or not groups:
        report=Path(context['stage'])/'failure_summary.json'
        report.parent.mkdir(parents=True,exist_ok=True)
        frozen.atomic_save(report,dict(schema=SCHEMA,generation=context['generation'],
            status='INCOMPLETE',missing_gcfs=sorted(set(expected)-set(observed)),
            ready_groups=len(groups),expected_gcfs=len(expected),**counts))
        raise ValueError('Incomplete target GCF roster or no eligible groups')
    if frozen.digest(context['index']['path'])!=context['index_sha256']:
        raise ValueError('Target SQLite content changed during update')
    frozen.verify_stamp(context['index'])
    bundle=dict(schema=frozen.SCHEMA,contract=context['contract'],index_sha256=context['index_sha256'],groups=groups)
    target=root/'bundle.json'
    versions=root/'bundle_versions';versions.mkdir(exist_ok=True)
    # Lock publication among new producers; old legacy writer must be stopped by operator.
    with (root/'.bundle-publish.lock').open('a+b') as lock:
        fcntl.flock(lock.fileno(),fcntl.LOCK_EX)
        prior=None;sha=None
        if target.exists():
            prior,sha=manifest_bytes(target)
        if sha!=context['previous_bundle_sha256']:
            if prior!=bundle:
                raise ValueError('Bundle changed concurrently; refusing publication')
        if prior is not None:
            old_version=versions/(sha+'.json')
            if not old_version.exists():
                try:
                    os.link(target,old_version)
                except FileExistsError:
                    pass
            if frozen.digest(old_version)!=sha:
                raise ValueError('Prior bundle version identity conflict')
        with tempfile.TemporaryDirectory(dir=root,prefix='.bundle-publish-') as tmp:
            pending=Path(tmp)/'bundle.json'
            frozen.save(pending,bundle)
            new_sha=frozen.digest(pending)
            # Preserve exact serialized bytes and publish atomically.
            version=versions/(new_sha+'.json')
            if not version.exists():
                try:
                    os.link(pending,version)
                except FileExistsError:
                    pass
            if frozen.digest(version)!=new_sha:
                raise ValueError('Bundle version identity conflict')
            if prior!=bundle or not target.exists():
                os.replace(pending,target)
            else:
                new_sha=sha
            for directory in (root,versions):
                fd=os.open(directory,os.O_RDONLY|os.O_DIRECTORY)
                try:
                    os.fsync(fd)
                finally:
                    os.close(fd)
    frozen.atomic_save(output,dict(schema=SCHEMA,generation=context['generation'],
                            bundle_sha256=frozen.digest(target),groups=len(groups),
                            raw_records=sum(expected.values()),eligible_records=eligible,**counts))
    # Only this generation's duplicated hardlinks are removed after complete seal.
    # Published group archives remain linked at groups/<gid>/.
    stage=Path(context['stage'])
    try:
        if (stage/'shards').is_dir():
            (stage/'shards').rmdir()
        stage.rmdir()
    except OSError as error:
        # Publication is already complete; leave any unowned/nonempty staging
        # for explicit operator inspection, not a destructive global sweep.
        print(f'WARNING: retained generation directory {stage}: {error}',file=sys.stderr)
    print(Path(output).read_text(),flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--version',action='version',version=VERSION)
    sub=p.add_subparsers(dest='cmd',required=True)
    d=sub.add_parser('dispatch')
    for name in ('index','root','output'):
        d.add_argument('--'+name,type=Path,required=True)
    d.add_argument('--mode',choices=('reference','update'),required=True)
    d.add_argument('--sampling-unit',choices=('read','fragment'),required=True)
    d.add_argument('--min-mapq',type=int,required=True)
    d.add_argument('--coverage-alignment-policy',choices=('primary_only','primary_plus_supplementary'),required=True)
    d.add_argument('--m5-policy',choices=('strict','geometry_only'),required=True)
    d.add_argument('--min-reference-depth',type=float,required=True)
    d.add_argument('--batch-groups',type=int,required=True)
    d.add_argument('--batch-records',type=int,required=True)
    v=sub.add_parser('inventory')
    for name in ('index','batch','context','output'):
        v.add_argument('--'+name,type=Path,required=True)
    v.add_argument('--workers',type=int,required=True)
    v.add_argument('--max-files',type=int,required=True)
    v.add_argument('--target-mib',type=int,required=True)
    b=sub.add_parser('build')
    for name in ('group','shard','context','output'):
        b.add_argument('--'+name,type=Path,required=True)
    b.add_argument('--workers',type=int,required=True)
    g=sub.add_parser('gather')
    for name in ('group','context','output'):
        g.add_argument('--'+name,type=Path,required=True)
    g.add_argument('--workers',type=int,required=True)
    g.add_argument('--receipts',type=Path,nargs='+',required=True)
    s=sub.add_parser('seal')
    s.add_argument('--context',type=Path,required=True)
    s.add_argument('--roster',type=Path,required=True)
    s.add_argument('--output',type=Path,required=True)
    s.add_argument('--receipts',type=Path,nargs='*',default=[])
    a=p.parse_args()
    if a.cmd=='dispatch':
        c=frozen.contract(a.sampling_unit,a.min_mapq,a.coverage_alignment_policy,a.m5_policy,a.min_reference_depth)
        dispatch(a.index,a.root,a.output,a.mode,c,a.batch_groups,a.batch_records)
    elif a.cmd=='inventory':
        inventory(a.index,a.batch,a.context,a.output,a.workers,a.max_files,a.target_mib)
    elif a.cmd=='build':
        build_shard(a.group,a.shard,a.context,a.output,a.workers)
    elif a.cmd=='gather':
        gather(a.group,a.context,a.receipts,a.output,a.workers)
    else:
        seal(a.context,a.roster,a.receipts,a.output)


if __name__=='__main__':
    try:
        main()
    except MemoryError:
        print('Memory allocation failed',file=sys.stderr)
        raise SystemExit(137)
    except BrokenProcessPool as error:
        print(f'Decoder worker terminated abruptly: {error}',file=sys.stderr)
        raise SystemExit(75)
    except OSError as error:
        if error.errno in (errno.EIO,errno.ESTALE,errno.ETIMEDOUT,errno.EAGAIN,errno.ECONNRESET):
            print(str(error),file=sys.stderr)
            raise SystemExit(75)
        raise
