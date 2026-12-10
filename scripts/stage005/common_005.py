"""Shared, fail-closed input checks and deterministic serialization for stage 005."""
import argparse
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

CODE_ROOT = Path(__file__).resolve().parents[2]


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))


def write_json(path, obj):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(obj, ensure_ascii=False, indent=2, sort_keys=True,
                                    allow_nan=False) + '\n', encoding='utf-8')


def read_tsv(path):
    with Path(path).open(encoding='utf-8', newline='') as stream:
        return list(csv.DictReader(stream, delimiter='\t'))


def write_tsv(path, rows):
    if not rows:
        raise ValueError('Refusing to write a headerless empty table')
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    keys = list(rows[0])
    with Path(path).open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=keys, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for row in rows:
            if set(row) != set(keys):
                raise ValueError('Inconsistent table columns')
            writer.writerow({k: '' if v is None else json.dumps(v, ensure_ascii=False,
                              sort_keys=True) if isinstance(v, (list, dict, bool)) else v
                             for k, v in row.items()})


def verify_package(directory, expected_manifest=None):
    directory = Path(directory)
    manifest = directory / 'SHA256SUMS'
    if expected_manifest and sha(manifest) != expected_manifest:
        raise ValueError(f'Changed manifest: {manifest}')
    count = 0
    for line in manifest.read_text(encoding='utf-8').splitlines():
        if not line.strip():
            continue
        digest, filename = line.split('  ', 1)
        path = (directory / filename).resolve()
        if not path.is_relative_to(directory.resolve()):
            raise ValueError('Manifest path escapes package')
        if sha(path) != digest:
            raise ValueError(f'Changed frozen file: {path}')
        count += 1
    return count


def verify_inputs(project):
    project = Path(project)
    baseline = read_json(CODE_ROOT / 'data/reviews/005/input/baseline.json')
    result = {}
    for stage in ('003', '004'):
        result[stage] = verify_package(project / 'data/reviews' / stage,
                                      baseline['sha256'][stage + '/SHA256SUMS'])
    db = project.parent / 'amylodb/data/releases/amylodb-2026.12.03.graph1/amylodb.sqlite'
    if sha(db) != baseline['sha256']['amylodb.sqlite']:
        raise ValueError('Changed frozen AmyloDB')
    release = db.parent
    current_files = {str(p.relative_to(release)) for p in release.rglob('*') if p.is_file()}
    if current_files != set(baseline['release_files_sha256']):
        raise ValueError('Frozen release file inventory changed')
    for filename, digest in baseline['release_files_sha256'].items():
        if sha(release / filename) != digest:
            raise ValueError(f'Changed frozen release file: {filename}')
    for filename, digest in baseline['plan_sha256'].items():
        if sha(project / filename) != digest:
            raise ValueError(f'Changed stage plan: {filename}')
    family_sources = CODE_ROOT / 'data/reviews/005/input/family_sources'
    if sha(family_sources / 'manifest.json') != baseline['family_manifest_sha256']:
        raise ValueError('Changed frozen family source manifest')
    for source in read_json(family_sources / 'manifest.json'):
        if sha(family_sources / (source['accession'] + '.json')) != source['sha256']:
            raise ValueError('Changed frozen UniProt annotation')
    return result


def unique_index(rows, key):
    index = {r[key]: r for r in rows}
    if len(index) != len(rows):
        raise ValueError(f'Duplicate {key}')
    return index


def load_selected(project, verify=True):
    if verify:
        verify_inputs(project)
    results = Path(project) / 'data/reviews/004/results'
    admissions = unique_index(read_tsv(results / 'pilot_admission.tsv'), 'observation_id')
    materials = unique_index(read_tsv(results / 'materials.tsv'), 'observation_id')
    grouping = unique_index(read_tsv(results / 'grouping.tsv'), 'case_id')
    all_arms = read_tsv(results / 'assay_arms.tsv')
    unique_index(all_arms, 'case_id')
    arms = [r for r in all_arms if r['decision'] == 'ADMIT']
    if len(admissions) != 63 or len(arms) != 30 or len(grouping) != 30:
        raise ValueError('Unexpected cohort population')
    if Counter(r['model_label'] for r in arms) != {'1': 25, '0': 5}:
        raise ValueError('Unexpected label balance')
    selected = []
    for arm in sorted(arms, key=lambda x: x['case_id']):
        oid = arm['observation_id']
        if admissions[oid]['decision'] != 'ADMIT' or materials[oid]['decision'] != 'ADMIT':
            raise ValueError('Inconsistent candidate/arm admission')
        selected.append({'arm': arm, 'material': materials[oid],
                         'admission': admissions[oid], 'grouping': grouping[arm['case_id']]})
    frozen = read_json(CODE_ROOT / 'data/reviews/005/input/selected_30.json')
    if selected != sorted(frozen, key=lambda r: r['arm']['case_id']):
        raise ValueError('Selected inputs differ from the stage005 snapshot')
    return selected


def number(value):
    return None if value in ('', None) else float(value)


def validate_output(project, out):
    project, out = Path(project).resolve(), Path(out).resolve()
    protected = [project / 'data/reviews/003', project / 'data/reviews/004',
                 project.parent / 'amylodb']
    for path in protected:
        if out.is_relative_to(path.resolve()):
            raise ValueError(f'Output points into protected data: {out}')


def arguments(description):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument('--project', type=Path, default=CODE_ROOT)
    parser.add_argument('--out', type=Path, default=CODE_ROOT / 'data/reviews/005/results')
    return parser.parse_args()
