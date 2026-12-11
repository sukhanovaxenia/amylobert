"""Frozen inputs and deterministic outputs for a no-training audit."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PACKAGE = ROOT / 'data/reviews/008'


def read(path):
    return json.loads(Path(path).read_text())


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, ensure_ascii=False,
                                    allow_nan=False).encode()).hexdigest()


def dump(path, obj):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, ensure_ascii=False, sort_keys=True, indent=2,
                               allow_nan=False) + '\n')


def tsv(path):
    with Path(path).open() as stream:
        return list(csv.DictReader(stream, delimiter='\t'))


def emit(out, name, rows, columns=None):
    dump(out / (name + '.json'), rows)
    columns = columns or (list(rows[0]) if rows else None)
    if columns is None:
        return
    with (out / (name + '.tsv')).open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for row in rows:
            if set(row) != set(columns):
                raise ValueError('Nonrectangular output')
            writer.writerow({k: '' if v is None else json.dumps(v, ensure_ascii=False, sort_keys=True)
                             if isinstance(v, (list, dict, bool)) else v for k, v in row.items()})


def specification():
    path = ROOT / 'configs/stage008/descriptor_specification.json'
    if sha(path) != read(PACKAGE / 'input/descriptor_lock.json')['specification_sha256']:
        raise ValueError('Changed preregistered descriptor specification')
    return read(path)


def verify(project):
    project = Path(project); baseline = read(PACKAGE / 'input/baseline.json')
    for rel, expected in {**baseline['frozen_review_files_sha256'], **baseline['old_code_sha256']}.items():
        if sha(project / rel) != expected:
            raise ValueError('Changed frozen file: ' + rel)
    release = project.parent / 'amylodb/data/releases/amylodb-2026.12.03.graph1'
    for name, expected in baseline['release_sha256'].items():
        if sha(release / name) != expected:
            raise ValueError('Changed release file: ' + name)
    if sha(PACKAGE / 'input/README_before_008.md') != baseline['readme_before_008_sha256']:
        raise ValueError('Changed historical README007 snapshot')
    for line in (project / 'data/reviews/007/PROJECT_SHA256SUMS').read_text().splitlines():
        expected, rel = line.split('  ', 1)
        path = PACKAGE / 'input/README_before_008.md' if rel == 'README.md' else project / rel
        if sha(path) != expected:
            raise ValueError('Historical project manifest mismatch: ' + rel)
    specification()
    return {'frozen_review_files': len(baseline['frozen_review_files_sha256']),
            'release_files': len(baseline['release_sha256']), 'old_code_files': len(baseline['old_code_sha256'])}


def inputs(project):
    verify(project)
    data = {n: {x['case_id']: x for x in read(Path(project) / f'data/reviews/005/results/{n}.json')}
            for n in ['features', 'metadata', 'labels']}
    data['groups'] = {x['case_id']: x for x in read(Path(project) / 'data/reviews/006/results/group_mapping.json')}
    if any(len(x) != 30 or set(x) != set(data['features']) for x in data.values()):
        raise ValueError('Unexpected cohort')
    if sum(x['model_label'] for x in data['labels'].values()) != 25:
        raise ValueError('Unexpected labels')
    return data


def protect(project, out):
    protected = [Path(project) / 'data/reviews' / s for s in ['003', '004', '005', '006', '007']]
    protected.append(Path(project).parent / 'amylodb')
    if any(Path(out).resolve().is_relative_to(p.resolve()) for p in protected):
        raise ValueError('Output points into frozen inputs')


def arguments():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--project', type=Path, default=ROOT)
    p.add_argument('--out', type=Path, default=PACKAGE / 'results')
    return p.parse_args()
