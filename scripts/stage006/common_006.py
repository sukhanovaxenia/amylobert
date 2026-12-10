"""Frozen inputs and serialization for stage 006; no fitting or imputing."""
import argparse
import csv
import hashlib
import importlib.metadata
import importlib.util
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def read(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def dump(path, obj):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, ensure_ascii=False, sort_keys=True, indent=2,
                               allow_nan=False) + '\n', encoding='utf-8')


def table(path, rows, columns=None):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    columns = columns or list(rows[0])
    with path.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for row in rows:
            if set(row) != set(columns):
                raise ValueError('Nonrectangular table')
            writer.writerow({k: '' if v is None else json.dumps(v, ensure_ascii=False, sort_keys=True)
                             if isinstance(v, (dict, list, bool)) else v for k, v in row.items()})


def emit(out, name, rows, columns=None):
    dump(out / (name + '.json'), rows)
    if rows or columns:
        table(out / (name + '.tsv'), rows, columns)


def check_manifest(directory, expected):
    directory = Path(directory)
    if sha(directory / 'SHA256SUMS') != expected:
        raise ValueError(f'Changed manifest {directory}')
    count = 0
    for line in (directory / 'SHA256SUMS').read_text().splitlines():
        digest, filename = line.split('  ', 1)
        path = (directory / filename).resolve()
        if not path.is_relative_to(directory.resolve()) or sha(path) != digest:
            raise ValueError(f'Changed frozen file {filename}')
        count += 1
    return count


def verify(project):
    project = Path(project)
    baseline = read(ROOT / 'data/reviews/006/input/baseline.json')
    counts = {s: check_manifest(project / 'data/reviews' / s, digest)
              for s, digest in baseline['stage_manifest_sha256'].items()}
    manifest = project / 'data/reviews/005/PROJECT_SHA256SUMS'
    if sha(manifest) != baseline['stage005_project_manifest_sha256']:
        raise ValueError('Changed historical project manifest')
    for line in manifest.read_text().splitlines():
        digest, filename = line.split('  ', 1)
        # README is a living entry point. Its historical bytes are frozen in 006 input.
        path = ROOT / 'data/reviews/006/input/README_before_006.md' if filename == 'README.md' else project / filename
        if sha(path) != digest:
            raise ValueError(f'Changed stage005 project file {filename}')
    for package, version in baseline['runtime_versions'].items():
        if importlib.metadata.version(package) != version:
            raise ValueError(f'Changed runtime {package}')
    module = import_stage005(project, 'common_005')
    module.verify_inputs(project)
    return counts


def import_stage005(project, name):
    location = Path(project) / 'scripts/stage005'
    sys.path.insert(0, str(location))
    spec = importlib.util.spec_from_file_location('frozen_' + name, location / (name + '.py'))
    module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    return module


def inputs(project):
    verify(project)
    location = Path(project) / 'data/reviews/005/results'
    values = {name: read(location / (name + '.json')) for name in ['features', 'metadata', 'labels', 'pairwise', 'mandatory_edges']}
    for name in ['features', 'metadata', 'labels']:
        rows = values[name]; index = {r['case_id']: r for r in rows}
        if len(rows) != 30 or len(index) != 30:
            raise ValueError('Unexpected cohort')
        values[name] = index
    if not (set(values['features']) == set(values['metadata']) == set(values['labels'])):
        raise ValueError('Mismatched case IDs')
    if sum(r['model_label'] for r in values['labels'].values()) != 25:
        raise ValueError('Unexpected labels')
    return values


def arguments(description):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument('--project', type=Path, default=ROOT)
    parser.add_argument('--out', type=Path, default=ROOT / 'data/reviews/006/results')
    return parser.parse_args()


def protect(project, out):
    for path in [Path(project) / 'data/reviews' / s for s in ['003', '004', '005']] + [Path(project).parent / 'amylodb']:
        if Path(out).resolve().is_relative_to(path.resolve()):
            raise ValueError('Output points into frozen inputs')
