"""Immutable inputs and deterministic outputs for a provenance-only audit."""
import argparse
import collections
import itertools
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PACKAGE = ROOT / 'data/reviews/012_cycle2'


def read(path):
    return json.loads(Path(path).read_text())


def sha(path):
    import hashlib
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump(path, value):
    Path(path).write_text(json.dumps(value, ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False) + '\n')


def tsv(path):
    import csv
    with Path(path).open() as stream:return list(csv.DictReader(stream, delimiter='\t'))


def emit(out, name, rows, columns=None):
    import csv
    dump(out / (name + '.json'), rows)
    columns = columns or list(dict.fromkeys(k for row in rows for k in row))
    with (out / (name + '.tsv')).open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k: '' if v is None else json.dumps(v, ensure_ascii=False, sort_keys=True)
                             if isinstance(v, (list, dict, bool)) else v for k, v in row.items()})


def verify(project):
    base = read(PACKAGE / 'input/baseline.json')
    for rel, expected in {**base['frozen_review_files_sha256'], **base['old_code_sha256']}.items():
        if sha(project / rel) != expected:raise ValueError('Frozen input changed: ' + rel)
    release = project.parent / 'amylodb/data/releases/amylodb-2026.12.03.graph1'
    for rel, expected in base['release_sha256'].items():
        if sha(release / rel) != expected:raise ValueError('Release changed: ' + rel)
    snapshot = PACKAGE / 'input/README_before_cycle2.md'
    if sha(snapshot) != base['readme_before_cycle2_sha256']:raise ValueError('README012 snapshot changed')
    for line in (project / 'data/reviews/012/PROJECT_SHA256SUMS').read_text().splitlines():
        expected, rel = line.split('  ', 1)
        if sha(snapshot if rel == 'README.md' else project / rel) != expected:raise ValueError('Manifest012 mismatch: ' + rel)
    manifest = PACKAGE / 'SHA256SUMS'
    if manifest.exists():
        for line in manifest.read_text().splitlines():
            expected, rel = line.split('  ', 1)
            if sha(PACKAGE / rel) != expected:raise ValueError('Sealed012_cycle2 changed: ' + rel)
    return {'frozen_review_files': len(base['frozen_review_files_sha256']), 'old_code_files': len(base['old_code_sha256']), 'release_files': len(base['release_sha256'])}

