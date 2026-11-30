"""Independent update tests; no old Nextflow work directory or -resume."""
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import sqlite3
import subprocess
import sys

import numpy as np
import pytest

from bin import raw_reference_geometry as frozen
from bin import raw_reference_update as update
from test_raw_query_vnext import _fixture, _bam


def add_group(tmp_path, gcf='GCF_2.1', count=5):
    fna=tmp_path/(gcf+'.fna')
    fai=tmp_path/(gcf+'.fai')
    shutil.copyfile(tmp_path/'GCF_1.1.fna',fna)
    shutil.copyfile(tmp_path/'GCF_1.1.fai',fai)
    m5=hashlib.md5(('A'*400).encode()).hexdigest()
    with sqlite3.connect(tmp_path/'reference.sqlite') as db:
        db.execute('INSERT INTO reference_genomes VALUES (?,?,?)',(gcf,str(fna),str(fai)))
        for i in range(count):
            path=tmp_path/f'{gcf}-{i}.bam'
            _bam(path,m5,short_last=i%2==0)
            db.execute('INSERT INTO reference_records (Sample,CramFilePath,GCFID,Coverage,Depth) VALUES (?,?,?,?,?)',
                       (f'{gcf}-s{i}',str(path),gcf,'50','6'))


def seed_old(tmp_path, publish):
    root=tmp_path/'geometry'; plan=tmp_path/'old-plan'
    c=frozen.contract('read',0,'primary_only','strict',5)
    frozen.plan(tmp_path/'reference.sqlite',plan,root,c)
    spec,=plan.glob('group-*.json')
    receipt=tmp_path/'old-receipt.json'
    frozen.build(spec,root,receipt)
    gid=spec.stem.removeprefix('group-')
    if publish:
        frozen.seal(plan/'manifest.json',root,[receipt],tmp_path/'old-seal.json')
    return root,c,gid


def run_update(tmp_path,root,c,number,mode='update'):
    index=tmp_path/'reference.sqlite'
    dispatch=tmp_path/f'dispatch-{number}'
    update.dispatch(index,root,dispatch,mode,c,1,2)
    jobs=update.read_tsv(dispatch/'jobs.tsv')
    group_jobs={}
    receipts=[]
    for i,row in enumerate(jobs):
        directory=tmp_path/f'inventory-{number}-{i}'
        update.inventory(index,row['spec'],row['context'],directory,1,2,256)
        receipts.append(directory/'ready.json')
        for job in update.read_tsv(directory/'tasks.tsv'):
            group_jobs.setdefault(job['gid'],[]).append(job)
    for gid,rows in group_jobs.items():
        result=[]
        for job in rows:
            p=tmp_path/f'{number}-{gid}-{job["shard_id"]}.json'
            update.build_shard(job['group'],job['shard'],job['context'],p,1)
            result.append(p)
        p=tmp_path/f'{number}-{gid}-gather.json'
        update.gather(rows[0]['group'],rows[0]['context'],result,p,1)
        receipts.append(p)
    out=tmp_path/f'sealed-{number}.json'
    update.seal(dispatch/'context.json',dispatch/'roster.json',receipts,out)
    return json.loads(out.read_text()),group_jobs


@pytest.mark.parametrize('published',[False,True])
def test_update_reuses_published_groups_and_builds_only_new(tmp_path,monkeypatch,published):
    _fixture(tmp_path)
    root,c,old_gid=seed_old(tmp_path,published)
    old_dir=root/'groups'/old_gid
    old_manifest=(old_dir/'manifest.json').read_bytes()
    old_archive,=old_dir.glob('*.npz')
    old_stat=old_archive.stat()
    old_bundle=(root/'bundle.json').read_bytes() if published else None
    add_group(tmp_path,count=5)
    real=update.extract_once
    decoded=[]
    def traced(path,*args,**kwargs):
        assert Path(path).name!='reference.bam', 'Existing group re-decoded'
        decoded.append(str(path))
        return real(path,*args,**kwargs)
    monkeypatch.setattr(update,'extract_once',traced)
    result,jobs=run_update(tmp_path,root,c,1)
    assert result['groups']==2 and result['reused']==1 and result['built']==1
    assert result['eligible_records']==6
    assert len(decoded)==5 and len(jobs)==1
    assert len(next(iter(jobs.values())))==3
    assert (old_dir/'manifest.json').read_bytes()==old_manifest
    assert old_archive.stat().st_ino==old_stat.st_ino
    assert old_archive.stat().st_mtime_ns==old_stat.st_mtime_ns
    if published:
        sha=hashlib.sha256(old_bundle).hexdigest()
        assert (root/'bundle_versions'/f'{sha}.json').read_bytes()==old_bundle
    bundle=frozen.ReferenceBundle(root,tmp_path/'reference.sqlite',c)
    new_gid=bundle.info['groups']['GCF_2.1']['id']
    # Independent frozen old plan/build, using identical target index and policies.
    truth=tmp_path/'truth'; plan=tmp_path/'truth-plan'
    frozen.plan(tmp_path/'reference.sqlite',plan,truth,c)
    frozen.build(plan/f'group-{new_gid}.json',truth,tmp_path/'truth-receipt.json')
    expected=truth/'groups'/new_gid
    actual=root/'groups'/new_gid
    a=json.loads((actual/'manifest.json').read_text())
    b=json.loads((expected/'manifest.json').read_text())
    assert a['layout']==b['layout'] and set(a['records'])==set(b['records'])
    for rid,row in a['records'].items():
        ref=b['records'][rid]
        for k in ('source','sample','source_sha256','archive','capacities'):
            assert row[k]==ref[k]
        with np.load(actual/row['archive'],allow_pickle=False) as x,np.load(expected/ref['archive'],allow_pickle=False) as y:
            assert set(x.files)==set(y.files)
            for k in x.files:
                assert np.array_equal(x[k],y[k]),k
    # New independent update: no cached task state, no geometry builds.
    decoded.clear()
    bundle_bytes=(root/'bundle.json').read_bytes()
    second,jobs2=run_update(tmp_path,root,c,2)
    assert second['reused']==2 and second['built']==0 and not jobs2 and not decoded
    assert (root/'bundle.json').read_bytes()==bundle_bytes


def test_dispatch_does_not_stat_sources_and_seal_refuses_missing(tmp_path,monkeypatch):
    _fixture(tmp_path)
    root=tmp_path/'geometry';c=frozen.contract('read',0,'primary_only','strict',5)
    stamp=frozen.stamp
    def only_sql(path):
        assert Path(path).resolve()==(tmp_path/'reference.sqlite').resolve()
        return stamp(path)
    monkeypatch.setattr(frozen,'stamp',only_sql)
    dispatch=tmp_path/'dispatch'
    update.dispatch(tmp_path/'reference.sqlite',root,dispatch,'reference',c,1,2)
    with pytest.raises(ValueError,match='Incomplete target'):
        update.seal(dispatch/'context.json',dispatch/'roster.json',[],tmp_path/'sealed.json')
    assert not (root/'bundle.json').exists()


def test_corrupt_existing_archive_not_silently_rebuilt(tmp_path):
    _fixture(tmp_path)
    root,c,gid=seed_old(tmp_path,False)
    archive,=(root/'groups'/gid).glob('*.npz')
    with archive.open('ab') as handle:
        handle.write(b'corrupt')
    dispatch=tmp_path/'dispatch'
    update.dispatch(tmp_path/'reference.sqlite',root,dispatch,'update',c,1,2)
    job,=update.read_tsv(dispatch/'jobs.tsv')
    with pytest.raises(ValueError,match='Published archive changed'):
        update.inventory(tmp_path/'reference.sqlite',job['spec'],job['context'],tmp_path/'inventory',1,2,256)
    assert not (root/'bundle.json').exists()


NEXTFLOW=os.environ.get('COVERAGEMAP_TEST_NEXTFLOW')
ROOT=Path(__file__).resolve().parents[1]

@pytest.mark.skipif(not NEXTFLOW,reason='Set COVERAGEMAP_TEST_NEXTFLOW for actual DSL2 integration')
def test_real_reference_update_dag(tmp_path):
    _fixture(tmp_path)
    root,c,gid=seed_old(tmp_path,False)
    add_group(tmp_path,count=5)
    override=tmp_path/'local.config'
    override.write_text("conda.enabled=false\n"+f"env.PATH='{Path(sys.executable).parent}:'+System.getenv('PATH')\n")
    env=dict(os.environ,NXF_SYNTAX_PARSER='v2',PYTHONDONTWRITEBYTECODE='1')
    for i,expected in ((1,3),(2,0)):
        trace=tmp_path/f'trace-{i}.tsv'
        out=tmp_path/f'out-{i}'
        cmd=[NEXTFLOW,'-C',f'{ROOT}/raw_query/nextflow.config,{override}','run',str(ROOT/'raw_query/main.nf'),
             '-profile','local','-work-dir',str(tmp_path/f'work-{i}'),'--run_mode','update',
             '--index',str(tmp_path/'reference.sqlite'),'--reference_geometry_dir',str(root),
             '--reference_inventory_batch_groups','1','--reference_inventory_batch_records','2',
             '--reference_inventory_cpus','1','--reference_build_cpus','1','--reference_gather_cpus','1',
             '--reference_shard_files','2','--outdir',str(out),'-with-trace',str(trace)]
        run=subprocess.run(cmd,cwd=tmp_path,env=env,text=True,capture_output=True,timeout=180)
        (tmp_path/f'console-{i}.log').write_text(run.stdout+run.stderr)
        assert run.returncode==0,run.stdout+run.stderr
        with trace.open() as handle:
            rows=list(csv.DictReader(handle,delimiter='\t'))
        assert sum('RAW_REFERENCE_INVENTORY (' in row['name'] for row in rows)==2
        assert sum('RAW_REFERENCE_SOURCE_SHARD (' in row['name'] for row in rows)==expected
        assert sum('RAW_REFERENCE_GCF_GATHER (' in row['name'] for row in rows)==int(expected>0)
        assert (out/'sealed.json').is_file()
