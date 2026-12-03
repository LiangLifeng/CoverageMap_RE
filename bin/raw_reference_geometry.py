#!/usr/bin/env python3
"""Explicit reference geometry preparation; native query never builds references."""
import argparse
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import sqlite3
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
from bin.coverage_core import (canonical_reference, read_reference, read_reference_index,
                               layout_metadata)
from bin.raw_cram_pool import extract_once
from bin.raw_geometry_cache import geometry_key, _write_cache, _read_cache, CACHE_SCHEMA
from bin.native_query_engine import NativeError

SCHEMA = 'raw-reference-geometry-1'


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for b in iter(lambda: handle.read(4*1024*1024), b''):
            h.update(b)
    return h.hexdigest()


def stamp(path):
    p = Path(path).resolve(strict=True)
    st = p.stat()
    if not p.is_file() or not st.st_size:
        raise ValueError(f'Not a nonempty file: {p}')
    return dict(path=str(p), size=st.st_size, mtime_ns=st.st_mtime_ns, inode=st.st_ino)


def verify_stamp(info):
    if stamp(info['path']) != info:
        raise NativeError(f"Reference resource changed: {info['path']}")


def identity(data):
    return hashlib.sha256(json.dumps(data, sort_keys=True, allow_nan=False).encode()).hexdigest()


def save(path, data):
    with Path(path).open('x') as handle:
        json.dump(data, handle, sort_keys=True, allow_nan=False)
        handle.write('\n')
        handle.flush()
        os.fsync(handle.fileno())


def atomic_save(path, data):
    path = Path(path)
    with tempfile.TemporaryDirectory(dir=path.parent, prefix='.seal-') as tmp:
        pending = Path(tmp)/'manifest.json'
        save(pending, data)
        try:
            os.link(pending, path)
        except FileExistsError:
            if json.loads(path.read_text()) != data:
                raise NativeError(f'Existing sealed resource differs: {path}')


def contract(sampling_unit, min_mapq, coverage_alignment_policy, m5_policy, min_reference_depth):
    import pysam
    sources = Path(__file__).resolve().parent
    implementation = {name: digest(sources/name) for name in
                      ('raw_reference_geometry.py','raw_geometry_cache.py','raw_cram_pool.py',
                       'coverage_core.py','alignment_geometry.py')}
    return dict(schema=SCHEMA, geometry_schema=CACHE_SCHEMA,
                geometry_implementation=implementation, numpy_version=np.__version__, pysam_version=pysam.__version__,
                sampling_unit=sampling_unit, min_mapq=int(min_mapq),
                coverage_alignment_policy=coverage_alignment_policy, m5_policy=m5_policy,
                min_reference_depth=float(min_reference_depth), strict_reference=True)


def policies(c):
    return {k:c[k] for k in ('sampling_unit','min_mapq','coverage_alignment_policy','m5_policy','strict_reference')}


def plan(index, output, root, c):
    if not math.isfinite(c['min_reference_depth']) or c['min_reference_depth'] < 0 or c['min_mapq'] < 0:
        raise ValueError('Invalid reference depth floor or MAPQ')
    root = Path(root).resolve()
    root.mkdir(parents=True, exist_ok=True)
    (root/'groups').mkdir(exist_ok=True)
    index_sha = digest(index)
    if (root/'bundle.json').exists():
        old = json.loads((root/'bundle.json').read_text())
        if old['contract'] != c or old['index_sha256'] != index_sha:
            raise ValueError('Sealed reference bundle has different index/policies; use a new root')
    output = Path(output)
    output.mkdir()
    groups = []
    with sqlite3.connect(Path(index).resolve().as_uri()+'?mode=ro', uri=True) as db:
        db.row_factory = sqlite3.Row
        row = db.execute("SELECT value FROM metadata WHERE key='schema'").fetchone()
        if row is None or json.loads(row[0]) != 'coverage-raw-cram-index-1':
            raise ValueError('Require raw CRAM SQLite index')
        records = db.execute('SELECT r.id,r.Sample,r.GCFID,r.CramFilePath,r.Depth,g.FnaFilePath,g.FaiFilePath '
                             'FROM reference_records r LEFT JOIN reference_genomes g ON r.GCFID=g.GCFID '
                             'ORDER BY r.GCFID,r.id')
        for gcf, rows in itertools.groupby(records, key=lambda r:r['GCFID']):
            sources=[]
            fna=fai=None
            for row in rows:
                depth=float(row['Depth'])
                if not math.isfinite(depth) or depth<0:
                    raise ValueError(f'Invalid reference depth: {gcf}')
                if depth<=0 or depth<c['min_reference_depth']:
                    continue
                if fna is None:
                    fna,fai=stamp(row['FnaFilePath']),stamp(row['FaiFilePath'])
                source=stamp(row['CramFilePath'])
                sources.append(dict(id=row['id'],sample=row['Sample'],source=source))
            if not sources:
                continue
            spec=dict(schema=SCHEMA,gcf=gcf,contract=c,fna=fna,fai=fai,sources=sources)
            gid=identity(spec)
            save(output/f'group-{gid}.json',spec)
            groups.append(dict(gcf=gcf,id=gid,count=len(sources)))
    if not groups:
        raise ValueError('No eligible reference geometry groups')
    save(output/'manifest.json',dict(schema=SCHEMA,contract=c,index_sha256=index_sha,groups=groups))


def validate_group(root, gid, expected=None):
    directory=Path(root)/'groups'/gid
    manifest=directory/'manifest.json'
    info=json.loads(manifest.read_text())
    sha=digest(manifest)
    if info['schema']!=SCHEMA or info['group_id']!=gid or (expected and sha!=expected):
        raise NativeError(f'Invalid reference group identity {gid}')
    for record in info['records'].values():
        archive=directory/record['archive']
        st=archive.stat()
        if not archive.is_file() or st.st_size!=record['archive_size'] or st.st_mtime_ns!=record['archive_mtime_ns']:
            raise NativeError(f'Missing/changed sealed geometry: {archive}')
    return info, sha


def build(spec_path, root, receipt):
    spec=json.loads(Path(spec_path).read_text())
    if spec['schema']!=SCHEMA:
        raise ValueError('Invalid geometry build specification')
    gid=identity(spec)
    root=Path(root).resolve()
    directory=root/'groups'/gid
    if directory.exists():
        info, sha=validate_group(root,gid)
        for source in spec['sources']:
            verify_stamp(source['source'])
        verify_stamp(spec['fna']); verify_stamp(spec['fai'])
        save(receipt,dict(id=gid,manifest_sha256=sha,count=len(info['records']),reused=True))
        return
    c=spec['contract']
    verify_stamp(spec['fna']); verify_stamp(spec['fai'])
    layout=canonical_reference(read_reference(spec['fna']['path']))
    indexed=canonical_reference(read_reference_index(spec['fai']['path']))
    if (layout.names,layout.lengths)!=(indexed.names,indexed.lengths):
        raise ValueError('FASTA/FAI dictionary mismatch')
    pol=policies(c)
    with tempfile.TemporaryDirectory(dir=root/'groups',prefix='.group-') as tmp:
        staging=Path(tmp)/'pending'
        staging.mkdir()
        records={}
        by_key={}
        for row in spec['sources']:
            source=row['source']
            verify_stamp(source)
            path=source['path']
            key=geometry_key(path,layout,pol)
            if key not in by_key:
                source_sha=digest(path)
                pool, observed, missing=extract_once(path,layout,**pol)
                verify_stamp(source)
                archive=staging/(key+'.npz')
                _write_cache(archive,pool,observed,missing)
                capacities={}
                for side,label in ((None,'both'),(None,'all'),(1,'read1'),(2,'read2')):
                    values=pool.unit_bases if side is None else pool.unit_bases[pool.unit_mate_sides==side]
                    capacities[label]=[int(values.sum(dtype=np.int64)),len(values)]
                ast=archive.stat()
                by_key[key]=dict(source=source,source_sha256=source_sha,archive=archive.name,
                                 archive_sha256=digest(archive),archive_size=ast.st_size,
                                 archive_mtime_ns=ast.st_mtime_ns,capacities=capacities)
                del pool
            records[str(row['id'])]=dict(by_key[key],sample=row['sample'])
        verify_stamp(spec['fna']); verify_stamp(spec['fai'])
        info=dict(schema=SCHEMA,group_id=gid,gcf=spec['gcf'],contract=c,
                  fna=dict(spec['fna'],sha256=digest(spec['fna']['path'])),
                  fai=dict(spec['fai'],sha256=digest(spec['fai']['path'])),
                  layout=layout_metadata(layout),records=records)
        save(staging/'manifest.json',info)
        try:
            os.rename(staging,directory)
        except OSError:
            if not directory.exists():
                raise
        info,sha=validate_group(root,gid)
        if len(info['records'])!=len(spec['sources']):
            raise ValueError('Geometry group source count mismatch')
    save(receipt,dict(id=gid,manifest_sha256=sha,count=len(info['records']),reused=False))


def seal(manifest, root, receipts, output):
    spec=json.loads(Path(manifest).read_text())
    observed={}
    for path in receipts:
        row=json.loads(Path(path).read_text())
        if row['id'] in observed:
            raise ValueError('Duplicate reference group receipt')
        observed[row['id']]=row
    if set(observed)!={g['id'] for g in spec['groups']}:
        raise ValueError('Missing or unexpected reference group receipts')
    groups={}
    for g in spec['groups']:
        row=observed[g['id']]
        info,sha=validate_group(root,g['id'],row['manifest_sha256'])
        if info['gcf']!=g['gcf'] or info['contract']!=spec['contract'] or len(info['records'])!=g['count'] or row['count']!=g['count']:
            raise ValueError('Reference group contract/count mismatch')
        groups[g['gcf']]=dict(id=g['id'],manifest_sha256=sha,count=g['count'])
    published=dict(schema=SCHEMA,contract=spec['contract'],index_sha256=spec['index_sha256'],groups=groups)
    atomic_save(Path(root)/'bundle.json',published)
    save(output,dict(bundle_sha256=digest(Path(root)/'bundle.json'),groups=len(groups),status='SEALED'))


class ReferenceBundle:
    """Batch admission: immutable bundle and required source/axis identities."""
    def __init__(self, root, index, c):
        self.root=Path(root).resolve(strict=True)
        manifest=self.root/'bundle.json'
        self.info=json.loads(manifest.read_text())
        if self.info['schema']!=SCHEMA or self.info['contract']!=c or self.info['index_sha256']!=digest(index):
            raise NativeError('Reference geometry bundle/index/policy mismatch; explicitly prepare compatible reference')
        self.sha=digest(manifest)
        self.groups={}
        self.checked=set()

    def attach(self, spec):
        gcf=spec['query']['GCFID']
        if gcf not in self.groups:
            row=self.info['groups'].get(gcf)
            if row is None:
                raise NativeError(f'Missing sealed reference geometry for {gcf}')
            try:
                info,_=validate_group(self.root,row['id'],row['manifest_sha256'])
                if info['gcf']!=gcf or info['contract']!=self.info['contract'] or len(info['records'])!=row['count']:
                    raise NativeError(f'Invalid sealed reference group for {gcf}')
                for k in ('fna','fai'):
                    verify_stamp({a:b for a,b in info[k].items() if a!='sha256'})
            except (OSError,ValueError,KeyError) as exc:
                raise NativeError(f'Invalid sealed reference group: {gcf}: {exc}') from exc
            self.groups[gcf]=info
        info=self.groups[gcf]
        if str(Path(spec['fna']).resolve())!=info['fna']['path'] or str(Path(spec['fai']).resolve())!=info['fai']['path']:
            raise NativeError('Query plan FASTA/FAI identity differs from bundle')
        spec['reference_bundle_sha256']=self.sha
        spec['reference_layout']=info['layout']
        for ref in spec['references']:
            row=info['records'].get(str(ref['id']))
            if not row or row['source']['path']!=ref['CramFilePath'] or row['sample']!=ref['Sample']:
                raise NativeError(f"Reference source not in sealed group: {ref['id']}")
            if row['source']['path'] not in self.checked:
                try:
                    verify_stamp(row['source'])
                except (OSError,ValueError) as exc:
                    raise NativeError(f"Reference source changed: {ref['id']}: {exc}") from exc
                self.checked.add(row['source']['path'])
            archive=self.root/'groups'/info['group_id']/row['archive']
            ref['geometry']=dict(row,archive=str(archive))


def load_reference(ref, layout, *, pool_factory=None):
    """Fail closed; never decode or recreate reference geometry in query mode."""
    row=ref['geometry']
    archive=Path(row['archive'])
    try:
        st=archive.stat()
        if st.st_size!=row['archive_size'] or st.st_mtime_ns!=row['archive_mtime_ns']:
            raise NativeError(f'Sealed geometry changed: {archive}')
        pool,observed,missing=_read_cache(archive,layout,pool_factory=pool_factory)
        return pool,observed,missing,True
    except (OSError,ValueError,KeyError,EOFError) as exc:
        raise NativeError(f'Invalid sealed reference geometry {archive}: {exc}') from exc


def main():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest='command',required=True)
    plan_p=sub.add_parser('plan')
    for k in ('index','output','root'):
        plan_p.add_argument('--'+k,type=Path,required=True)
    plan_p.add_argument('--sampling-unit',choices=('read','fragment'),required=True)
    plan_p.add_argument('--min-mapq',type=int,required=True)
    plan_p.add_argument('--coverage-alignment-policy',choices=('primary_only','primary_plus_supplementary'),required=True)
    plan_p.add_argument('--m5-policy',choices=('strict','geometry_only'),required=True)
    plan_p.add_argument('--min-reference-depth',type=float,required=True)
    build_p=sub.add_parser('build')
    for k in ('spec','root','receipt'):
        build_p.add_argument('--'+k,type=Path,required=True)
    seal_p=sub.add_parser('seal')
    for k in ('manifest','root','output'):
        seal_p.add_argument('--'+k,type=Path,required=True)
    seal_p.add_argument('--receipts',nargs='+',type=Path,required=True)
    a=p.parse_args()
    if a.command=='plan':
        plan(a.index,a.output,a.root,contract(a.sampling_unit,a.min_mapq,a.coverage_alignment_policy,a.m5_policy,a.min_reference_depth))
    elif a.command=='build':
        build(a.spec,a.root,a.receipt)
    else:
        seal(a.manifest,a.root,a.receipts,a.output)


if __name__=='__main__':
    main()
