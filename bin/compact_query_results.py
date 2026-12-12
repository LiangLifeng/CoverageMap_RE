"""One score-level result per query and one shared configuration per batch."""
import csv
import gzip
import json
import os
from pathlib import Path
import tempfile

SCHEMA = 'coverage-query-compact-1'
FILE = 'result.json.gz'
PARAMETERS = 'run_parameters.json.gz'
COMMON = {
    'alpha': 'alpha', 'requested_draws': 'reference_draws',
    'sampling_tolerance_bp': 'sampling_tolerance_bp',
    'insufficient_reference_policy': 'insufficient_reference_policy',
    'min_reference_depth': 'min_reference_depth', 'requested_bin_count': 'bin_count',
    'nominal_window_size': 'window_size',
}


def shared_parameters(root, config, *, code_identity, threads, stub, result_storage="compact"):
    """Publish once using a fully written hard link; concurrent readers see no partial JSON."""
    root = Path(root)
    data = dict(schema=SCHEMA, config={k: v for k, v in config.items()
                                     if k not in ('geometry_cache_dir', 'result_storage')},
                result_storage=result_storage, code_identity=code_identity,
                threads=threads, stub=stub,
                retained_data=('Final results, draw/null scores, thresholds and source identities; no window data'
                               if result_storage == 'compact' else 'Full results, arrays, coordinates and process audits'))
    payload = (json.dumps(data, sort_keys=True, allow_nan=False) + '\n').encode()
    payload = gzip.compress(payload, mtime=0)
    target = root / PARAMETERS
    root.mkdir(parents=True, exist_ok=True)
    if not target.exists():
        with tempfile.NamedTemporaryFile(prefix='.parameters-', dir=root) as temp:
            temp.write(payload)
            temp.flush()
            try:
                os.link(temp.name, target)
            except FileExistsError:
                pass
    if target.is_symlink() or target.read_bytes() != payload:
        try:
            with gzip.open(target, 'rt') as handle:
                previous = json.load(handle)
            differences = [k for k in sorted(set(previous) | set(data)) if previous.get(k) != data.get(k)]
            if 'config' in differences:
                old, new = previous.get('config', {}), data['config']
                differences += ['config.'+k for k in sorted(set(old)|set(new)) if old.get(k)!=new.get(k)]
            detail = ', '.join(differences)
        except (OSError, ValueError, TypeError):
            detail = 'unreadable existing batch parameters'
        raise ValueError(f'Batch parameters/code changed; use a fresh outdir ({detail})')
    return data


def _table(path):
    if not path.is_file():
        return []
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt', newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def publish(source, destination, spec, execution):
    """Only publish compact evidence; all process artifacts stay in owned scratch."""
    source, destination = Path(source), Path(destination)
    summary = json.loads((source / 'summary.json').read_text())
    draws = _table(source / 'draws.tsv.gz')
    nulls = _table(source / 'null.tsv.gz')
    ids = {int(d[k]) for d in draws for k in ('reference_id', 'original_reference_id') if d.get(k)}
    sources = [{k: r[k] for k in ('id', 'Sample', 'GCFID', 'CramFilePath', 'Depth') if k in r}
               for r in spec['references'] if r['id'] in ids]
    thresholds = []
    # Primary draw/null records are already stored above; retain only additional thresholds here.
    for directory in sorted((source / 'jaccard_thresholds').glob('t*'))[1:]:
        thresholds.append(dict(summary=_table(directory / 'summary.tsv'),
                               draws=_table(directory / 'draws.tsv.gz'),
                               null=_table(directory / 'null.tsv.gz')))
    result = dict(schema=SCHEMA, result={k: v for k, v in summary.items() if k not in COMMON},
                  query=spec['query'], sources=sources, draws=draws, null=nulls,
                  methods=_table(source / 'decision_methods.tsv'),
                  sensitivity=_table(source / 'sensitivity.tsv'), thresholds=thresholds,
                  execution=execution)
    if execution['exit_code']:
        result['logs'] = {p.name: p.read_text(errors='replace') for p in
                          (source / 'score.stderr.log', source / 'score.stdout.log')
                          if p.is_file() and p.stat().st_size}
    destination.mkdir()  # Never replace an existing query implicitly.
    with tempfile.TemporaryDirectory(prefix='.result-', dir=destination) as temporary:
        pending = Path(temporary) / FILE
        with pending.open('xb') as raw:
            with gzip.GzipFile(filename='', fileobj=raw, mode='wb', mtime=0) as handle:
                handle.write((json.dumps(result, sort_keys=True, allow_nan=False) + '\n').encode())
        os.replace(pending, destination / FILE)


def load(directory, *, parameters=None):
    """Fully parse gzip/CRC and validate evidence before returning a rehydrated result."""
    directory = Path(directory)
    try:
        with gzip.open(directory / FILE, 'rt') as handle:
            result = json.load(handle)
        if parameters is None:
            with gzip.open(directory.parent.parent / PARAMETERS, 'rt') as handle:
                parameters = json.load(handle)
        if (parameters['schema'] != SCHEMA or result['schema'] != SCHEMA
                or parameters['result_storage'] != 'compact'):
            raise ValueError('Unknown compact result schema')
        summary, execution = result['result'], result['execution']
        if (execution['schema'] != 'raw-query-chunk-result-1'
                or type(execution['exit_code']) is not int
                or execution['stub'] != parameters['stub']):
            raise ValueError('Invalid compact execution receipt')
        if summary['query_id'] != directory.name or execution['result_storage'] != 'compact':
            raise ValueError('Wrong compact query identity')
        if execution['code_identity'] != parameters['code_identity']:
            raise ValueError('Compact batch/result code mismatch')
        for name in ('methods', 'draws', 'null', 'sensitivity', 'sources', 'thresholds'):
            if not isinstance(result[name], list):
                raise ValueError(f'Invalid compact evidence: {name}')
        for key, config_key in COMMON.items():
            if config_key in parameters['config']:
                summary[key] = parameters['config'][config_key]
        if bool(execution['exit_code']) != (summary['status'] == 'ERROR') or (
                execution['exit_code'] and summary['detection_status'] != 'NOT_EVALUATED'):
            raise ValueError('Inconsistent compact failure receipt')
        if not result['methods']:
            raise ValueError('Missing compact method evidence')
        if summary['status'] == 'COMPLETE':
            count = int(summary['requested_draws'])
            if execution['exit_code'] or len(result['draws']) != count:
                raise ValueError('Incomplete compact draw receipt')
            draw_ids = {int(row['draw_id']) for row in result['draws']}
            if draw_ids != set(range(count)) or any(r['status'] != 'READY' for r in result['draws']):
                raise ValueError('Invalid compact draw identities')
            for metric in ('jaccard', 'pearson'):
                null_ids = [int(r['left_draw']) for r in result['null'] if r['metric'] == metric]
                if len(null_ids) != count or set(null_ids) != draw_ids:
                    raise ValueError('Incomplete compact null receipt')
        return result
    except (OSError, EOFError, ValueError, KeyError, TypeError) as error:
        raise ValueError(f'Invalid compact result {directory}: {error}') from error
