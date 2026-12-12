"""Recovery contract: retries never change scientific identities or kill healthy branches."""
import csv
import base64
import errno
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from types import SimpleNamespace

import pytest
from bin import raw_reference_update as update
from bin import raw_reference_geometry as frozen
from test_raw_query_vnext import _fixture
from test_raw_reference_update import seed_old, add_group
from test_raw_query_chunk import options
from bin import raw_query_chunk as chunk
from bin import raw_cram_query as scorer
from bin.result_storage import read_text

ROOT=Path(__file__).resolve().parents[1]
NEXTFLOW=os.environ.get('COVERAGEMAP_TEST_NEXTFLOW')


def prepared(tmp_path):
    _fixture(tmp_path)
    root,c,gid=seed_old(tmp_path,False)
    add_group(tmp_path,count=3)
    dispatch=tmp_path/'dispatch'
    update.dispatch(tmp_path/'reference.sqlite',root,dispatch,'update',c,1,2)
    tasks=[];ready=[]
    for i,row in enumerate(update.read_tsv(dispatch/'jobs.tsv')):
        p=tmp_path/f'inventory-{i}'
        update.inventory(tmp_path/'reference.sqlite',row['spec'],row['context'],p,1,2,256)
        tasks+=update.read_tsv(p/'tasks.tsv');ready.append(p/'ready.json')
    return root,c,dispatch,tasks,ready


def test_shard_retry_after_publication_before_receipt(tmp_path,monkeypatch):
    root,c,d,tasks,ready=prepared(tmp_path)
    job=tasks[0];receipt=tmp_path/'receipt.json'
    real=frozen.atomic_save
    def interrupt(path,data):
        if Path(path)==receipt:raise OSError(errno.EIO,'simulated receipt I/O loss')
        return real(path,data)
    monkeypatch.setattr(frozen,'atomic_save',interrupt)
    with pytest.raises(OSError):
        update.build_shard(job['group'],job['shard'],job['context'],receipt,1)
    monkeypatch.setattr(frozen,'atomic_save',real)
    monkeypatch.setattr(update,'extract_once',lambda *a,**k:pytest.fail('retry decoded published shard'))
    update.build_shard(job['group'],job['shard'],job['context'],receipt,1)
    before=receipt.read_bytes()
    update.build_shard(job['group'],job['shard'],job['context'],receipt,1)
    assert receipt.read_bytes()==before
    context=update.load(job['context'])
    archive=next((Path(context['stage'])/'shards'/job['gid']/f"{int(job['shard_id']):06d}").glob('*.npz'))
    raw=bytearray(archive.read_bytes());raw[20]^=1
    st=archive.stat();archive.write_bytes(raw);os.utime(archive,ns=(st.st_atime_ns,st.st_mtime_ns))
    with pytest.raises(ValueError,match='archive content changed'):
        update.build_shard(job['group'],job['shard'],job['context'],tmp_path/'corrupt.json',1)


def test_gather_and_seal_replay_after_publication(tmp_path,monkeypatch):
    root,c,d,tasks,ready=prepared(tmp_path)
    receipts=[]
    for job in tasks:
        out=tmp_path/(job['shard_id']+'.json')
        update.build_shard(job['group'],job['shard'],job['context'],out,1);receipts.append(out)
    job=tasks[0];out=tmp_path/'gather.json';real=frozen.atomic_save
    def interrupt(path,data):
        if Path(path)==out:raise OSError(errno.EIO,'simulated gather receipt loss')
        return real(path,data)
    monkeypatch.setattr(frozen,'atomic_save',interrupt)
    with pytest.raises(OSError):
        update.gather(job['group'],job['context'],receipts,out,1)
    directory=root/'groups'/job['gid'];manifest=(directory/'manifest.json').read_bytes()
    stats={p.name:(p.stat().st_ino,p.stat().st_mtime_ns) for p in directory.glob('*.npz')}
    shutil.rmtree(Path(update.load(job['context'])['stage'])/'shards'/job['gid'])
    monkeypatch.setattr(frozen,'atomic_save',real)
    update.gather(job['group'],job['context'],receipts,out,1)
    assert (directory/'manifest.json').read_bytes()==manifest
    assert stats=={p.name:(p.stat().st_ino,p.stat().st_mtime_ns) for p in directory.glob('*.npz')}
    target=tmp_path/'sealed.json'
    update.seal(d/'context.json',d/'roster.json',ready+[out],target)
    before=(root/'bundle.json').read_bytes()
    update.seal(d/'context.json',d/'roster.json',ready+[out],target)
    assert (root/'bundle.json').read_bytes()==before


def test_incomplete_roster_has_explicit_failure_without_bundle(tmp_path):
    root,c,d,tasks,ready=prepared(tmp_path)
    with pytest.raises(ValueError,match='Incomplete target'):
        update.seal(d/'context.json',d/'roster.json',ready,tmp_path/'sealed.json')
    summary=update.load(Path(update.load(d/'context.json')['stage'])/'failure_summary.json')
    assert summary['status']=='INCOMPLETE' and summary['missing_gcfs']==['GCF_2.1']
    assert not (root/'bundle.json').exists()


@pytest.mark.parametrize('code,expected',[(-15,143),(-9,137),(143,143),(137,137),(1,1)])
def test_child_failure_keeps_resource_exit_code(tmp_path,monkeypatch,code,expected):
    spec,_=_fixture(tmp_path);args=options(tmp_path,[spec])
    monkeypatch.setattr(chunk.subprocess,'run',lambda *a,**k:type('R',(),{'returncode':code})())
    assert chunk.run(args)==expected
    saved=json.loads(read_text(args.results_root/spec['query_id']/'summary.json'))
    assert saved['status']=='ERROR' and saved['detection_status']=='NOT_EVALUATED'
    assert not list(args.temp_root.iterdir())


@pytest.mark.parametrize('error,code',[(MemoryError('allocation'),137),(OSError(errno.EIO,'I/O'),75),(ValueError('input'),1)])
def test_score_reports_retryable_resources_and_unscored_result(tmp_path,monkeypatch,error,code):
    spec,_=_fixture(tmp_path)
    path=tmp_path/'spec.json';path.write_text(json.dumps(spec))
    def fail(*a,**k):raise error
    monkeypatch.setattr(scorer,'calculate',fail)
    output=tmp_path/'score'
    assert scorer.score(SimpleNamespace(spec=path,output=output,stub=False))==code
    assert json.loads((output/'summary.json').read_text())['status']=='ERROR'


@pytest.mark.skipif(not NEXTFLOW,reason='Set COVERAGEMAP_TEST_NEXTFLOW')
@pytest.mark.parametrize('exhaust',[False,True])
def test_all_raw_processes_retry_and_do_not_cancel_healthy_work(tmp_path,exhaust):
    names=['RAW_REFERENCE_DISPATCH','RAW_REFERENCE_INVENTORY','RAW_REFERENCE_SOURCE_SHARD',
           'RAW_REFERENCE_GCF_GATHER','RAW_REFERENCE_SEAL','RAW_QUERY_PLAN','RAW_QUERY_CHUNK',
           'RAW_QUERY_CHUNK_COLLECT','RAW_QUERY_DIAGNOSTICS']
    definitions=[]
    for name in names:
        fail="exit 143" if exhaust and name=='RAW_REFERENCE_SOURCE_SHARD' else 'test "${task.attempt}" -gt 1 || exit 143'
        definitions.append(f"""process {name} {{
    input:
    val id
    output:
    path 'done.txt', emit: result
    script:
    \"\"\"
    if [ "${{id}}" = retry ]; then {fail}; fi
    printf '%s %s\\n' '${{task.attempt}}' '${{task.cpus}}' > done.txt
    \"\"\"
}}
""")
    source=tmp_path/'policy.nf'
    source.write_text('\n'.join(definitions)+'\nworkflow {\n'+
        '\n'.join(f"    {name}(channel.of('retry','healthy'))" for name in names)+'\n}\n')
    override=tmp_path/'local.config'
    override.write_text('conda.enabled=false\n'+
        'params.reference_inventory_cpus=1\nparams.reference_gather_cpus=1\nparams.reference_build_cpus=1\n'+
        'params.query_cpus=1\nparams.diagnostics_cpus=1\nparams.task_retry_cpu_cap=4\n')
    trace=tmp_path/'trace.tsv'
    command=[NEXTFLOW,'-C',f'{ROOT}/raw_query/nextflow.config,{override}','run',str(source),
             '-profile','local','-work-dir',str(tmp_path/'work'),'-with-trace',str(trace)]
    run=subprocess.run(command,cwd=tmp_path,text=True,capture_output=True,timeout=240,
                       env=dict(os.environ,NXF_SYNTAX_PARSER='v2',PYTHONDONTWRITEBYTECODE='1'))
    (tmp_path/'console.log').write_text(run.stdout+run.stderr)
    assert (run.returncode!=0)==exhaust,run.stdout+run.stderr
    rows=list(csv.DictReader(trace.open(),delimiter='\t'))
    # Every stage's independent healthy task completed, even when one exhausted retries.
    for name in names:
        stage=[r for r in rows if r['name'].split(' (')[0]==name]
        assert sum(r['status']=='COMPLETED' for r in stage)==(1 if exhaust and name=='RAW_REFERENCE_SOURCE_SHARD' else 2),stage
        assert sum(r['status']=='FAILED' for r in stage)==(3 if exhaust and name=='RAW_REFERENCE_SOURCE_SHARD' else 1),stage
        for r in stage:
            if r['status']=='COMPLETED':
                a,z=r['hash'].split('/');p=next((tmp_path/'work'/a).glob(z+'*'))/'done.txt'
                attempt,cpus=map(int,p.read_text().split())
                assert cpus==2**(attempt-1)
    assert 'Killing running tasks' not in (tmp_path/'.nextflow.log').read_text()


@pytest.mark.skipif(not NEXTFLOW,reason='Set COVERAGEMAP_TEST_NEXTFLOW')
@pytest.mark.parametrize('exhaust',[False,True])
def test_real_dag_resource_retry_preserves_other_gcfs(tmp_path,exhaust):
    _fixture(tmp_path)
    root,c,gid=seed_old(tmp_path,False)
    original=(root/'groups'/gid/'manifest.json').read_bytes()
    add_group(tmp_path,count=3)
    add_group(tmp_path,gcf='GCF_3.1',count=1)
    config=tmp_path/'fault.config'
    # beforeScript runs before input staging. Export a command wrapper so the
    # staged input is inspected inside the main command, then fail before
    # computation when exhausted or after publication when recoverable.
    if exhaust:
        fault=('\'raw_reference_update.py() { '
            'if [ "$1" = build ] && grep -q GCF_2.1 group.json; then exit 143; fi; '
            'command raw_reference_update.py "$@"; }; export -f raw_reference_update.py\'')
    else:
        fault=('\'raw_reference_update.py() { command raw_reference_update.py "$@"; '
            'if [ "$1" = build ] && grep -q GCF_2.1 group.json && [ \'+task.attempt+\' = 1 ]; '
            'then exit 143; fi; }; export -f raw_reference_update.py\'')
    config.write_text("conda.enabled=false\n"+
        f"env.PATH='{Path(sys.executable).parent}:'+System.getenv('PATH')\n"+
        "process { withName: 'RAW_REFERENCE_SOURCE_SHARD' {\n"+
        f"    beforeScript = {{ {fault} }}\n"+
        "} }\n")
    trace=tmp_path/'trace.tsv';out=tmp_path/'out'
    command=[NEXTFLOW,'-C',f'{ROOT}/raw_query/nextflow.config,{config}','run',str(ROOT/'raw_query/main.nf'),
        '-profile','local','-work-dir',str(tmp_path/'work'),'--run_mode','update',
        '--index',str(tmp_path/'reference.sqlite'),'--reference_geometry_dir',str(root),
        '--reference_inventory_batch_groups','1','--reference_inventory_batch_records','2',
        '--reference_inventory_cpus','1','--reference_build_cpus','1','--reference_build_workers','1',
        '--reference_gather_cpus','1','--reference_shard_files','2','--outdir',str(out),'-with-trace',str(trace)]
    run=subprocess.run(command,cwd=tmp_path,text=True,capture_output=True,timeout=240,
        env=dict(os.environ,NXF_SYNTAX_PARSER='v2',PYTHONDONTWRITEBYTECODE='1'))
    (tmp_path/'console.log').write_text(run.stdout+run.stderr)
    assert (run.returncode!=0)==exhaust,run.stdout+run.stderr
    groups=[json.loads(p.read_text())['gcf'] for p in (root/'groups').glob('*/manifest.json')]
    assert 'GCF_3.1' in groups and 'GCF_1.1' in groups
    assert (root/'groups'/gid/'manifest.json').read_bytes()==original
    rows=list(csv.DictReader(trace.open(),delimiter='\t'))
    failures=[r for r in rows if 'RAW_REFERENCE_SOURCE_SHARD (' in r['name'] and r['status']=='FAILED']
    assert len(failures)==(6 if exhaust else 2),rows
    assert all(r['exit']=='143' for r in failures)
    assert not any(r['status']=='ABORTED' for r in rows)
    assert 'Killing running tasks' not in (tmp_path/'.nextflow.log').read_text()
    if exhaust:
        assert 'GCF_2.1' not in groups and not (root/'bundle.json').exists()
        report,=root.glob('.updates/*/failure_summary.json')
        summary=update.load(report)
        assert summary['missing_gcfs']==['GCF_2.1'] and summary['status']=='INCOMPLETE'
        assert not (out/'sealed.json').exists()
    else:
        assert update.load(root/'bundle.json')['groups'].keys()=={'GCF_1.1','GCF_2.1','GCF_3.1'}
        assert (out/'sealed.json').is_file()


@pytest.mark.skipif(not NEXTFLOW,reason='Set COVERAGEMAP_TEST_NEXTFLOW')
def test_nhb_query_budget_and_fixed_threads_on_retry(tmp_path):
    # Exercise the module's Rust caller-budget guard with a small Python payload;
    # the scoring algorithm itself is outside this scheduler/admission test.
    spec,_=_fixture(tmp_path)
    payload=base64.b64encode(json.dumps(spec).encode()).decode()
    source=tmp_path/'guard.nf'
    source.write_text(f"include {{ RAW_QUERY_CHUNK }} from '{ROOT}/modules/local/raw_query_chunk/main'\n"+
        "workflow { RAW_QUERY_CHUNK(channel.value(tuple([id:'budget'], ['"+payload+"'], [])), "+
        f"channel.value(files('{ROOT}/bin/*.py'))) }}\n")
    config=tmp_path/'guard.config'
    fault=('\'raw_query_chunk.py() { command raw_query_chunk.py "$@"; '
        'if [ "$1" != --version ] && [ \'+task.attempt+\' = 1 ]; '
        'then exit 143; fi; }; export -f raw_query_chunk.py\'')
    config.write_text("conda.enabled=false\n"+
        f"env.PATH='{Path(sys.executable).parent}:'+System.getenv('PATH')\n"+
        "params.query_cpus=1\nparams.query_memory='4 GB'\nparams.query_native_memory_mib=256\n"+
        f"params.query_tmp_dir='{tmp_path}'\n"+
        "process { withName: 'RAW_QUERY_CHUNK' { beforeScript = { "+fault+" } } }\n")
    trace=tmp_path/'trace.tsv'
    run=subprocess.run([NEXTFLOW,'-C',f'{ROOT}/raw_query/nextflow.config,{config}','run',str(source),
        '-profile','local,nhb','-work-dir',str(tmp_path/'work'),'-with-trace',str(trace)],
        cwd=tmp_path,text=True,capture_output=True,timeout=180,
        env=dict(os.environ,NXF_SYNTAX_PARSER='v2',PYTHONDONTWRITEBYTECODE='1'))
    (tmp_path/'console.log').write_text(run.stdout+run.stderr)
    assert run.returncode==0,run.stdout+run.stderr
    rows=list(csv.DictReader(trace.open(),delimiter='\t'))
    assert sorted((r['status'],r['exit']) for r in rows)==[('COMPLETED','0'),('FAILED','143')]
    for row in rows:
        a,z=row['hash'].split('/');work=next((tmp_path/'work'/a).glob(z+'*'))
        assert '--threads 1' in (work/'.command.sh').read_text()
        if row['status']=='COMPLETED':assert 'REUSED q00000001' in (work/'.command.out').read_text()

