#!/usr/bin/env python3
"""Lossless query arrays, shared coordinates and legacy result export."""
import argparse
from contextlib import contextmanager
import errno
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import tempfile

SCHEMA = 'coverage-query-lossless-1'
COORD_SCHEMA = 'coverage-query-coordinates-1'
MANIFEST = 'result_storage.json'
COORD_FILES = ('edges.npy', 'window_lengths.npy', 'windows.tsv')
BLOCK = 1024 * 1024


def artifact_path(path):
    path = Path(path)
    return path if path.is_file() else Path(str(path) + '.gz')


def read_text(path):
    path = artifact_path(path)
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt') as handle:
        return handle.read()


def json_bytes(value):
    return (json.dumps(value, sort_keys=True, allow_nan=False) + '\n').encode()


def gzip_file(source, destination):
    """Keep complete original bytes, including the NPY header and byte order."""
    with Path(source).open('rb') as src, Path(destination).open('xb') as raw:
        with gzip.GzipFile(filename='', fileobj=raw, mode='wb', mtime=0,
                           compresslevel=6) as target:
            shutil.copyfileobj(src, target, BLOCK)


def _coordinate_description(directory, spec):
    layout = json.loads((directory / 'layout.json').read_text())
    config = spec['config']
    return dict(schema=COORD_SCHEMA, GCFID=spec['query']['GCFID'],
                layout={key: layout[key] for key in ('names', 'lengths', 'md5')},
                window_policy='gcf-concat-v1', bin_count=config.get('bin_count'),
                window_size=config.get('window_size'))


def _check_coordinates(directory, expected):
    marker = artifact_path(directory / 'coordinates.json')
    if directory.is_symlink() or not marker.is_file():
        raise ValueError(f'Incomplete shared coordinates: {directory}')
    if json.loads(read_text(marker)) != expected:
        raise ValueError(f'Shared coordinate identity mismatch: {directory}')
    if not all((directory / (name + '.gz')).is_file() for name in COORD_FILES):
        raise ValueError(f'Missing shared coordinate file: {directory}')


def _publish_coordinates(directory, root, description):
    identity = hashlib.sha256(json_bytes(description)).hexdigest()
    root.mkdir(parents=True, exist_ok=True)
    if root.is_symlink():
        raise ValueError('Shared coordinate root must not be a symlink')
    final = root / identity
    if final.exists() or final.is_symlink():
        _check_coordinates(final, description)
        return final
    # Only a complete immutable directory becomes visible to other writers.
    with tempfile.TemporaryDirectory(prefix='.coordinates-', dir=root) as name:
        pending = Path(name)
        for filename in COORD_FILES:
            gzip_file(directory / filename, pending / (filename + '.gz'))
        with gzip.open(pending / 'coordinates.json.gz', 'wb') as handle:
            handle.write(json_bytes(description))
        try:
            os.rename(pending, final)
        except OSError as error:
            if error.errno not in (errno.EEXIST, errno.ENOTEMPTY):
                raise
            _check_coordinates(final, description)
    return final


def compact_result(directory, destination, coordinates_root, spec, *, successful):
    """Compact only this runner's private result, never an existing publication."""
    directory, destination = Path(directory), Path(destination)
    if (directory / MANIFEST).exists():
        raise ValueError('Result is already compacted')
    arrays = sorted(path.name for path in directory.glob('*.npy'))
    shared = None
    if successful and (directory / 'layout.json').is_file() and all(
            (directory / name).is_file() for name in COORD_FILES):
        description = _coordinate_description(directory, spec)
        shared_path = _publish_coordinates(directory, Path(coordinates_root), description)
        shared = dict(path=os.path.relpath(shared_path, destination), description=description)
        for name in COORD_FILES:
            (directory / name).unlink()
    for name in arrays:
        path = directory / name
        if path.exists():
            gzip_file(path, directory / (name + '.gz'))
            path.unlink()
    local_texts = []
    if (directory / 'windows.tsv').is_file():
        gzip_file(directory / 'windows.tsv', directory / 'windows.tsv.gz')
        (directory / 'windows.tsv').unlink()
        local_texts.append('windows.tsv')
    texts = {}
    for path in sorted(directory.rglob('*')):
        if not path.is_file() or path.suffix not in ('.json', '.jsonl', '.tsv', '.log'):
            continue
        target = Path(str(path) + ('.raw.gz' if Path(str(path) + '.gz').exists() else '.gz'))
        gzip_file(path, target)
        texts[str(path.relative_to(directory))] = str(target.relative_to(directory))
        path.unlink()
    with gzip.open(directory / (MANIFEST + '.gz'), 'wb') as handle:
        handle.write(json_bytes(dict(schema=SCHEMA, arrays=arrays, local_texts=local_texts,
                                     coordinates=shared, texts=texts)))


def _manifest(directory):
    path = artifact_path(directory / MANIFEST)
    if not path.is_file():
        return None
    saved = json.loads(read_text(path))
    if saved.get('schema') != SCHEMA:
        raise ValueError(f'Unknown result storage schema: {path}')
    for key, suffix in (('arrays', '.npy'), ('local_texts', '.tsv')):
        names = saved.get(key)
        if (not isinstance(names, list) or
                any(not isinstance(name, str) or Path(name).name != name or
                    not name.endswith(suffix) for name in names) or
                len(names) != len(set(names))):
            raise ValueError(f'Invalid storage file list: {path}')
    for original, compressed in saved.get('texts', {}).items():
        if any(Path(n).is_absolute() or '..' in Path(n).parts for n in (original, compressed)):
            raise ValueError('Invalid compressed text path')
        if not (directory / compressed).is_file():
            raise FileNotFoundError(directory / compressed)
    return saved


def _shared_path(directory, shared):
    description = shared['description']
    if description.get('schema') != COORD_SCHEMA:
        raise ValueError('Unknown coordinate schema')
    identity = hashlib.sha256(json_bytes(description)).hexdigest()
    relative = shared['path']
    # The only accepted external locator is this outdir's coordinate pool.
    if relative != f'../../coordinates/{identity}':
        raise ValueError('Invalid relative shared coordinate locator')
    path = directory / relative
    _check_coordinates(path, description)
    return path


def result_file(directory, name):
    """Resolve old/new files after resolving a staged query-directory symlink."""
    directory = Path(directory).resolve()
    if Path(name).name != name:
        raise ValueError('Result file name must be a basename')
    saved = _manifest(directory)
    if saved is not None and saved.get('coordinates') and name in COORD_FILES:
        return _shared_path(directory, saved['coordinates']) / (name + '.gz')
    plain, compressed = directory / name, directory / (name + '.gz')
    if plain.exists() and compressed.exists():
        raise ValueError(f'Ambiguous plain/compressed result: {name}')
    if saved is not None:
        listed = saved['arrays'] + saved['local_texts']
        if name not in listed:
            raise FileNotFoundError(directory / name)
        if not compressed.is_file():
            raise FileNotFoundError(compressed)
        return compressed
    if plain.is_file():
        return plain
    if compressed.is_file():
        return compressed
    raise FileNotFoundError(plain)


def has_array(directory, name):
    directory = Path(directory).resolve()
    saved = _manifest(directory)
    if saved is not None and (name in saved['arrays'] or
            (saved.get('coordinates') and name in COORD_FILES)):
        # A declared but missing artifact is corruption, not an optional absence.
        result_file(directory, name)
        return True
    try:
        result_file(directory, name)
        return True
    except FileNotFoundError:
        return False


@contextmanager
def _mapped_array(path):
    import numpy as np
    array = np.load(path, mmap_mode='r', allow_pickle=False)
    try:
        yield array
    finally:
        mapping = getattr(array, '_mmap', None)
        if mapping is not None:
            mapping.close()


@contextmanager
def open_array(directory, name, *, scratch_dir=None):
    """Stream to owned scratch before mmap: bounded RAM, guaranteed close/remove."""
    source = result_file(directory, name)
    if source.suffix != '.gz':
        with _mapped_array(source) as array:
            yield array
        return
    with tempfile.TemporaryDirectory(prefix='coverage-result-array-', dir=scratch_dir) as tmp:
        path = Path(tmp) / name
        with gzip.open(source, 'rb') as src, path.open('xb') as target:
            shutil.copyfileobj(src, target, BLOCK)
        with _mapped_array(path) as array:
            yield array


def validate_storage(directory):
    directory = Path(directory).resolve()
    saved = _manifest(directory)
    if saved is None:
        return
    if saved.get('coordinates'):
        _shared_path(directory, saved['coordinates'])
    for name in saved['arrays'] + saved['local_texts']:
        result_file(directory, name)


def export_legacy(directory, output):
    """Restore exact legacy bytes into a new directory; never modify the source."""
    directory, output = Path(directory).resolve(), Path(output)
    if output.exists() or output.is_symlink():
        raise FileExistsError(output)
    saved = _manifest(directory)
    validate_storage(directory)
    names = [] if saved is None else saved['arrays'] + saved['local_texts']
    if saved is not None and saved.get('coordinates'):
        names += ['windows.tsv']
    texts = {} if saved is None else saved.get('texts', {})
    skip = {MANIFEST, MANIFEST + '.gz', *(name + '.gz' for name in names), *texts.values()}
    # Claim ownership before copying so cleanup can never remove an existing path.
    output.mkdir()
    try:
        shutil.copytree(directory, output, dirs_exist_ok=True,
                        ignore=lambda path, children: [name for name in children
                            if str((Path(path)/name).relative_to(directory)) in skip])
        for original, compressed in texts.items():
            target = output / original
            target.parent.mkdir(parents=True, exist_ok=True)
            with gzip.open(directory / compressed, 'rb') as src, target.open('xb') as dest:
                shutil.copyfileobj(src, dest, BLOCK)
        for name in names:
            source = result_file(directory, name)
            opener = gzip.open if source.suffix == '.gz' else open
            with opener(source, 'rb') as src, (output / name).open('xb') as target:
                shutil.copyfileobj(src, target, BLOCK)
    except BaseException:
        shutil.rmtree(output)
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--version', action='version', version=SCHEMA)
    sub = parser.add_subparsers(dest='command', required=True)
    export = sub.add_parser('export', help='Restore full legacy query files to a new directory')
    export.add_argument('--query-dir', type=Path, required=True)
    export.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    try:
        export_legacy(args.query_dir, args.output)
    except (OSError, ValueError, KeyError, EOFError) as error:
        parser.exit(2, f'ERROR: {error}\n')


if __name__ == '__main__':
    main()
