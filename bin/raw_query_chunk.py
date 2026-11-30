#!/usr/bin/env python3
"""Run a bounded query chunk, committing results and cleaning scratch per query."""
import argparse
import base64
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import datetime
import socket
import uuid
import resource
import errno

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from bin.result_storage import compact_result, validate_storage, artifact_path, read_text
from bin import compact_query_results as compact

VERSION = '1.2.0'
SCHEMA = 'raw-query-chunk-result-1'


def spec_identity(spec):
    return hashlib.sha256(json.dumps(spec, sort_keys=True, allow_nan=False).encode()).hexdigest()


def code_identity(directory):
    digest = hashlib.sha256()
    for source in sorted(directory.glob('*.py')):
        digest.update(source.name.encode() + b'\0' + source.read_bytes() + b'\0')
    return digest.hexdigest()


def load_specs(path):
    specs, seen = [], set()
    for line in path.read_text().splitlines():
        spec = json.loads(base64.b64decode(line, validate=True))
        qid = spec['query_id']
        if not re.fullmatch(r'q[0-9]{8,}', qid) or qid in seen:
            raise ValueError(f'Invalid or duplicate query ID: {qid}')
        seen.add(qid)
        specs.append(spec)
    if not specs:
        raise ValueError('Query chunk is empty')
    return specs


def failure_receipt(output, spec, code):
    """Retain an explicit ERROR even if the child died before writing a receipt."""
    output.mkdir(exist_ok=True)
    summary = output / 'summary.json'
    if not summary.is_file():
        row = dict(query_id=spec['query_id'], Sample=spec['query'].get('Sample', ''),
                   GCFID=spec['query'].get('GCFID', ''), status='ERROR',
                   detection_status='NOT_EVALUATED', error=f'Scorer exited {code} without a receipt')
    else:
        row = json.loads(read_text(summary))
        if not code or row.get('status') == 'ERROR':
            return
        row.update(status='ERROR', detection_status='NOT_EVALUATED', error=f'Scorer exited {code}')
    summary.write_text(json.dumps(row, sort_keys=True) + '\n')
    with (output / 'summary.tsv').open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(row), delimiter='\t')
        writer.writeheader()
        writer.writerow(row)


def preserve_failure(source, audit):
    audit.mkdir(parents=True, exist_ok=True)
    for name in ('summary.json', 'summary.tsv', 'score.stderr.log', 'score.stdout.log', 'execution.json'):
        path = artifact_path(source / name)
        if path.is_file():
            shutil.copyfile(path, audit / path.name)


def run_query(spec, *, results_root, failure_root, temp_root, threads, code_dir, code_hash, stub,
              result_storage='compact', batch_parameters=None):
    qid = spec['query_id']
    identity = hashlib.sha256(json.dumps(
        [SCHEMA, code_hash, threads, stub, result_storage, spec], sort_keys=True, allow_nan=False).encode()).hexdigest()
    destination, audit = results_root / qid, failure_root / qid
    if destination.exists() or destination.is_symlink():
        if destination.is_symlink():
            raise ValueError(f'Unowned result {destination}; use a fresh outdir')
        if result_storage == 'compact':
            previous = compact.load(destination, parameters=batch_parameters)
            saved = previous['execution']
            if saved.get('identity') != identity and saved['exit_code'] == 0:
                raise ValueError(f'Result identity changed for {qid}; use a fresh outdir')
            if saved['exit_code'] == 0:
                print(f'REUSED {qid}', flush=True)
                return dict(query_id=qid, exit_code=0, reused=True, result_dir=str(destination))
            if spec['config'].get('query_engine') == 'rust':
                history = audit / ('previous-' + uuid.uuid4().hex)
                history.mkdir(parents=True)
                shutil.copy2(destination / compact.FILE, history / compact.FILE)
            shutil.rmtree(destination)  # Only a validated owned failed compact result.
    if destination.exists():
        marker = artifact_path(destination / 'execution.json')
        if destination.is_symlink() or not marker.is_file():
            raise ValueError(f'Incomplete or unowned result {destination}; use a fresh outdir')
        saved = json.loads(read_text(marker))
        if saved.get('schema') != SCHEMA or (saved.get('identity') != identity and saved.get('exit_code') == 0):
            raise ValueError(f'Result identity changed for {qid}; use a fresh outdir')
        summary = artifact_path(destination / 'summary.json')
        if not summary.is_file():
            raise ValueError(f'Missing receipt for {qid}; use a fresh outdir')
        row = json.loads(read_text(summary))
        if row.get('query_id') != qid:
            raise ValueError(f'Wrong result identity for {qid}')
        if saved['exit_code'] == 0:
            if row['status'] == 'ERROR' or not artifact_path(destination / 'decision_methods.tsv').is_file():
                raise ValueError(f'Incomplete successful result for {qid}; use a fresh outdir')
            if saved.get('result_storage') == 'lossless' and not artifact_path(destination / 'result_storage.json').is_file():
                raise ValueError(f'Missing result storage manifest for {qid}')
            validate_storage(destination)
            print(f'REUSED {qid}', flush=True)
            return dict(query_id=qid, exit_code=0, reused=True, result_dir=str(destination))
        preserve_failure(destination, audit)
        shutil.rmtree(destination)  # Only this runner's same-identity failed result.

    print(f'START {qid}', flush=True)
    with tempfile.TemporaryDirectory(prefix=f'coverage-query-{qid}-', dir=temp_root) as temporary:
        working = Path(temporary)
        runtime_spec = json.loads(json.dumps(spec))
        runtime_spec['config'].update(geometry_cache_dir=str(working / 'geometry'), threads=threads)
        runtime_spec['config']['result_storage'] = result_storage
        spec_path, output = working / 'spec.json', working / 'result'
        spec_path.write_text(json.dumps(runtime_spec, sort_keys=True, allow_nan=False))
        (working / 'tmp').mkdir()
        command = [sys.executable, str(code_dir / 'raw_cram_query.py'), 'score',
                   '--spec', str(spec_path), '--output', str(output)]
        if stub:
            command.append('--stub')
        environment = dict(os.environ, TMPDIR=str(working / 'tmp'), PYTHONDONTWRITEBYTECODE='1')
        native = runtime_spec['config'].get('query_engine') == 'rust' and not stub
        with (working / 'stdout').open('w') as stdout, (working / 'stderr').open('w') as stderr:
            if native:
                attempt = audit / ('attempt-' + uuid.uuid4().hex)
                attempt.mkdir(parents=True)
                environment['COVERAGEMAP_STAGE_EVENTS'] = str(attempt / 'stages.jsonl')
                with (attempt / 'events.jsonl').open('x') as events:
                    def event(stage, **fields):
                        events.write(json.dumps(dict(stage=stage, query_id=qid, attempt=attempt.name,
                            time=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                            job=os.getenv('SLURM_JOB_ID'), step=os.getenv('SLURM_STEP_ID'),
                            node=socket.gethostname(), **fields), sort_keys=True)+'\n')
                        events.flush()
                        os.fsync(events.fileno())
                    event('launch', parent_pid=os.getpid(), threads=threads)
                    process = subprocess.Popen(command, cwd=working, env=environment, stdout=stdout, stderr=stderr)
                    event('started', scorer_pid=process.pid)
                    code = process.wait()
                    event('exited', scorer_pid=process.pid, exit_code=code,
                          signal=-code if code<0 else None,
                          children_maxrss_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
            else:
                completed = subprocess.run(command, cwd=working, env=environment, stdout=stdout, stderr=stderr)
                code = completed.returncode
        if not (output / 'summary.json').is_file():
            code = code or 1
        failure_receipt(output, spec, code)
        if json.loads((output / 'summary.json').read_text()).get('status') == 'ERROR':
            code = code or 1
        shutil.copyfile(working / 'stdout', output / 'score.stdout.log')
        shutil.copyfile(working / 'stderr', output / 'score.stderr.log')
        execution = dict(schema=SCHEMA, identity=identity, spec_identity=spec_identity(spec),
                         code_identity=code_hash, stub=stub, exit_code=code,
                         result_storage=result_storage)
        if result_storage == 'compact':
            # A killed child may have no method receipt. Make unscored evidence explicit.
            if not (output / 'decision_methods.tsv').is_file():
                from bin.raw_query_outputs import unscored_outputs
                summary = json.loads((output / 'summary.json').read_text())
                unscored_outputs(output, summary, runtime_spec['config'])
            compact.publish(output, destination, spec, execution)
        if result_storage != 'compact':
            (output / 'execution.json').write_text(json.dumps(execution, sort_keys=True) + '\n')
        if result_storage == 'lossless':
            compact_result(output, destination, results_root.parent / 'coordinates', spec,
                           successful=code == 0)
        # Commit each final result to shared storage before deleting this query's scratch.
        if result_storage != 'compact':
            shutil.copytree(output, destination)
        if code and result_storage != 'compact':
            preserve_failure(destination, audit)
    # This line, and therefore the next query, is reached only after cleanup succeeds.
    print(f'CLEANED {qid} exit={code}', flush=True)
    return dict(query_id=qid, exit_code=code, reused=False, result_dir=str(destination))


def run(args):
    if args.threads < 1:
        raise ValueError('threads must be positive')
    result_storage = getattr(args, 'result_storage', 'compact')
    if result_storage not in ('compact', 'lossless'):
        raise ValueError('result-storage must be compact or lossless')
    temporary = args.temp_root.resolve(strict=True)
    if not temporary.is_dir():
        raise ValueError('temp-root must be an existing directory')
    specs = load_specs(args.payloads)
    results, failures = args.results_root.resolve(), args.failure_root.resolve()
    results.mkdir(parents=True, exist_ok=True)
    if result_storage != 'compact':
        failures.mkdir(parents=True, exist_ok=True)
    code_dir = Path(__file__).resolve().parent
    code_hash = code_identity(code_dir)
    if specs[0]['config'].get('query_engine') == 'rust' and specs[0]['config']['threads'] != args.threads:
        raise ValueError('Actual task.cpus differs from planned native thread allocation')
    if any(item['config'] != specs[0]['config'] for item in specs):
        raise ValueError('Batch requires one common configuration')
    batch_parameters = compact.shared_parameters(results.parent, specs[0]['config'], code_identity=code_hash,
                              threads=args.threads, stub=args.stub, result_storage=result_storage)
    exit_code = 0
    with args.receipts.open('x', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=['query_id', 'exit_code', 'reused', 'result_dir'],
                                delimiter='\t')
        writer.writeheader()
        for spec in specs:
            row = run_query(spec, results_root=results, failure_root=failures,
                            temp_root=temporary, threads=args.threads, code_dir=code_dir,
                            code_hash=code_hash, stub=args.stub, result_storage=result_storage,
                            batch_parameters=batch_parameters)
            writer.writerow(row)
            handle.flush()
            code = row['exit_code']
            if code in (-9, 137, -15, 143):
                exit_code = 143 if code in (-15, 143) else 137
            elif code == 75 and exit_code in (0,1):
                exit_code = 75
            elif code and not exit_code:
                exit_code = 1
            if specs[0]['config'].get('query_engine') == 'rust' and row['exit_code'] < 0:
                # Hand the resource signal to the scheduler's bounded retry policy.
                # Healthy committed queries are reused on the next task attempt.
                print('STOP_CHUNK: native scorer terminated by signal', flush=True)
                break
    return exit_code


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--version', action='version', version=VERSION)
    for name in ('payloads', 'results-root', 'failure-root', 'temp-root', 'receipts'):
        parser.add_argument('--' + name, type=Path, required=True)
    parser.add_argument('--threads', type=int, required=True)
    parser.add_argument('--stub', action='store_true')
    parser.add_argument('--result-storage', choices=('compact', 'lossless'), default='compact')
    args = parser.parse_args()
    try:
        return run(args)
    except MemoryError:
        print('Memory allocation failed',file=sys.stderr)
        return 137
    except (OSError, ValueError, KeyError) as error:
        print(str(error), file=sys.stderr)
        return 75 if isinstance(error, OSError) and error.errno in (
            errno.EIO, errno.ESTALE, errno.ETIMEDOUT, errno.EAGAIN, errno.ECONNRESET) else 1


if __name__ == '__main__':
    raise SystemExit(main())
