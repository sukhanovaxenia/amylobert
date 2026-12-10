"""Frozen inputs, pre-run configuration lock and deterministic serialization."""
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


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, ensure_ascii=False,
                                    allow_nan=False).encode()).hexdigest()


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


def emit(out, name, rows, columns=None):
    dump(out / (name + '.json'), rows)
    if not rows and columns is None:
        return
    columns = columns or list(rows[0])
    with (out / (name + '.tsv')).open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for row in rows:
            if set(row) != set(columns):
                raise ValueError('Nonrectangular output')
            writer.writerow({k: '' if v is None else json.dumps(v, ensure_ascii=False, sort_keys=True)
                             if isinstance(v, (list, dict, bool)) else v for k, v in row.items()})


def check_manifest(directory, expected):
    directory = Path(directory)
    if sha(directory / 'SHA256SUMS') != expected:
        raise ValueError(f'Changed manifest {directory}')
    count = 0
    for line in (directory / 'SHA256SUMS').read_text().splitlines():
        value, filename = line.split('  ', 1)
        path = (directory / filename).resolve()
        if not path.is_relative_to(directory.resolve()) or sha(path) != value:
            raise ValueError(f'Changed frozen file {filename}')
        count += 1
    return count


def import_stage006(project, name):
    location = Path(project) / 'scripts/stage006'; sys.path.insert(0, str(location))
    spec = importlib.util.spec_from_file_location('frozen_' + name, location / (name + '.py'))
    module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    return module


def configuration():
    path = ROOT / 'configs/stage007/pipeline.json'
    lock = read(ROOT / 'data/reviews/007/input/pre_run_lock.json')
    if sha(path) != lock['pipeline_config_sha256']:
        raise ValueError('Pre-run model configuration changed; do not silently select on test results')
    return read(path)


def verify(project):
    project = Path(project)
    baseline = read(ROOT / 'data/reviews/007/input/baseline.json')
    counts = {s: check_manifest(project / 'data/reviews' / s, value)
              for s, value in baseline['stage_manifest_sha256'].items()}
    manifest = project / 'data/reviews/006/PROJECT_SHA256SUMS'
    if sha(manifest) != baseline['stage006_project_manifest_sha256']:
        raise ValueError('Changed historical code manifest')
    for line in manifest.read_text().splitlines():
        value, filename = line.split('  ', 1)
        path = ROOT / 'data/reviews/007/input/README_before_007.md' if filename == 'README.md' else project / filename
        if sha(path) != value:
            raise ValueError(f'Changed historical code file {filename}')
    for name, version in baseline['runtime_versions'].items():
        if importlib.metadata.version(name) != version:
            raise ValueError(f'Changed runtime {name}')
    import_stage006(project, 'common_006').verify(project)
    lock = read(ROOT / 'data/reviews/007/input/pre_run_lock.json')
    for filename, key in [('data/reviews/005/results/feature_schema.json', 'source_feature_schema_sha256'),
                          ('data/reviews/006/results/split_audit.json', 'source_split_audit_sha256')]:
        if sha(project / filename) != lock[key]:
            raise ValueError('Pre-run input changed')
    configuration()
    return counts


def inputs(project):
    verify(project); p5 = Path(project) / 'data/reviews/005/results'; p6 = Path(project) / 'data/reviews/006/results'
    data = {n: {r['case_id']: r for r in read(p5 / (n + '.json'))} for n in ['features', 'labels', 'metadata']}
    data['schema'] = read(p5 / 'feature_schema.json')
    data['splits'] = read(p6 / 'split_audit.json')
    data['group_mapping'] = {r['case_id']: r for r in read(p6 / 'group_mapping.json')}
    if any(len(data[n]) != 30 for n in ['features', 'labels', 'metadata', 'group_mapping']):
        raise ValueError('Unexpected cohort')
    if sum(r['model_label'] for r in data['labels'].values()) != 25:
        raise ValueError('Unexpected class balance')
    return data


def protect(project, out):
    protected = [Path(project) / 'data/reviews' / s for s in ['003', '004', '005', '006']]
    protected.append(Path(project).parent / 'amylodb')
    if any(Path(out).resolve().is_relative_to(p.resolve()) for p in protected):
        raise ValueError('Output points into frozen inputs')


def arguments(description):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument('--project', type=Path, default=ROOT)
    parser.add_argument('--out', type=Path, default=ROOT / 'data/reviews/007/results')
    return parser.parse_args()
