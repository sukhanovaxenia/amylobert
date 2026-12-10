"""Diagnostic sequence comparisons and leakage groups; no final folds are assigned."""
import hashlib
import itertools
from collections import Counter, defaultdict
import Bio
from Bio import Align
from Bio.Align import substitution_matrices
from common_005 import (CODE_ROOT, arguments, load_selected, read_json,
                        write_json, write_tsv, validate_output)


def pair_metrics(seq_a, seq_b, mode, config):
    # Canonical orientation makes the first-optimum tie rule independent of input order.
    swapped = seq_b < seq_a
    target, query = (seq_b, seq_a) if swapped else (seq_a, seq_b)
    matrix = substitution_matrices.load(config['substitution_matrix'])
    aligner = Align.PairwiseAligner()
    aligner.mode = mode
    aligner.substitution_matrix = matrix
    aligner.open_gap_score = config['gap_open']
    aligner.extend_gap_score = config['gap_extend']
    aligner.epsilon = 1e-6
    iterator = iter(aligner.align(target, query))
    alignment = next(iterator, None)
    if alignment is None:
        return {'score': 0.0, 'identity': 0.0, 'similarity': 0.0, 'matches': 0,
                'positive_pairs': 0, 'paired_residues': 0, 'alignment_columns': 0,
                'coverage_a': 0.0, 'coverage_b': 0.0, 'start_a': None, 'end_a': None,
                'start_b': None, 'end_b': None, 'aligned_a': '', 'aligned_b': '',
                'multiple_optima': False}
    tie = next(iterator, None) is not None
    ga, gb = str(alignment[0]), str(alignment[1])
    ca, cb = alignment.coordinates[0], alignment.coordinates[1]
    if swapped:
        ga, gb = gb, ga
        ca, cb = cb, ca
    pairs = [(a, b) for a, b in zip(ga, gb) if a != '-' and b != '-']
    matches = sum(a == b for a, b in pairs)
    positive = sum(matrix[a, b] > 0 for a, b in pairs)
    width = len(ga)
    return {'score': float(alignment.score), 'identity': matches / width,
            'similarity': positive / width, 'matches': matches, 'positive_pairs': positive,
            'paired_residues': len(pairs), 'alignment_columns': width,
            'coverage_a': len(pairs) / len(seq_a), 'coverage_b': len(pairs) / len(seq_b),
            'start_a': int(ca[0]), 'end_a': int(ca[-1]),
            'start_b': int(cb[0]), 'end_b': int(cb[-1]),
            'aligned_a': ga, 'aligned_b': gb, 'multiple_optima': tie}


def components(case_ids, edges):
    ids = sorted(case_ids)
    if len(set(ids)) != len(ids):
        raise ValueError('Duplicate graph nodes')
    parent = {cid: cid for cid in ids}

    def find(cid):
        while parent[cid] != cid:
            parent[cid] = parent[parent[cid]]
            cid = parent[cid]
        return cid

    for a, b in edges:
        if a not in parent or b not in parent:
            raise ValueError('Unknown graph node')
        pa, pb = find(a), find(b)
        parent[max(pa, pb)] = min(pa, pb)
    groups = defaultdict(list)
    for cid in ids:
        groups[find(cid)].append(cid)
    result = {}
    for members in groups.values():
        gid = 'HG-' + hashlib.sha256('\n'.join(members).encode()).hexdigest()[:16]
        for cid in members:
            result[cid] = gid
    return result


def fold_violations(groups, assignments):
    if set(groups) != set(assignments):
        raise ValueError('Fold assignments must cover every case exactly')
    members = defaultdict(list)
    for cid, gid in groups.items():
        if assignments[cid] in ('', None):
            raise ValueError('Missing fold assignment')
        members[gid].append(cid)
    return [{'homology_group_id': gid, 'case_ids': sorted(cases),
             'folds': sorted({str(assignments[c]) for c in cases})}
            for gid, cases in sorted(members.items())
            if len({str(assignments[c]) for c in cases}) > 1]


def assert_no_fold_leakage(groups, assignments):
    violations = fold_violations(groups, assignments)
    if violations:
        raise ValueError(f'{len(violations)} components cross folds')


def mandatory_links(metadata, features, families, family_policy='parent_family'):
    if family_policy not in ('parent_family', 'shared_ig_superfamily'):
        raise ValueError('Unknown family policy')
    result = []
    for a, b in itertools.combinations(sorted(metadata), 2):
        ma, mb = metadata[a], metadata[b]
        pa, pb = set(ma['parent_keys']), set(mb['parent_keys'])
        if (pa | pb) - set(families):
            raise ValueError('Parent missing from explicit family audit')
        fa = {families[p]['family_id'] for p in pa}
        fb = {families[p]['family_id'] for p in pb}
        reasons = []
        if pa & pb:
            reasons.append('shared_parent')
        if fa & fb:
            reasons.append('shared_curated_family')
        if family_policy == 'shared_ig_superfamily':
            ba = {x for p in pa for x in families[p]['broad_shared_ids']}
            bb = {x for p in pb for x in families[p]['broad_shared_ids']}
            if ba & bb:
                reasons.append('shared_ig_superfamily:' + ','.join(sorted(ba & bb)))
        if ma['observation_id'] == mb['observation_id']:
            reasons.append('same_observation')
        if ma['legacy_strict_block'] and ma['legacy_strict_block'] == mb['legacy_strict_block']:
            reasons.append('same_legacy_strict_block')
        for view in ('raw', 'effective'):
            if features[a]['seq_' + view] == features[b]['seq_' + view]:
                reasons.append('identical_' + view)
        if reasons:
            result.append({'case_a': a, 'case_b': b, 'reasons': reasons})
    return result


def graph_scan(features, metadata, labels, pairs, config, families):
    mandatory_all = []
    global_pairs = [r for r in pairs if r['mode'] == 'global']
    memberships, component_rows, summaries, edge_rows, leaks = [], [], [], [], []
    legacy = {cid: m['legacy_fold'] for cid, m in metadata.items()}
    for policy in config['family_policies']:
        mandatory_all.extend([{'family_policy': policy, **r}
                              for r in mandatory_links(metadata, features, families, policy)])
    for policy, metric, view, threshold in itertools.product(config['family_policies'], config['metrics'],
                                                             config['sequence_views'], config['thresholds']):
        mandatory_pairs = {(r['case_a'], r['case_b']) for r in mandatory_all if r['family_policy'] == policy}
        scenario = f'{policy}_{metric}_{view}_{threshold:.2f}'
        selected = [r for r in global_pairs if (view == 'union' or r['sequence_view'] == view)
                    and r[metric] >= threshold]
        edges = mandatory_pairs | {(r['case_a'], r['case_b']) for r in selected}
        groups = components(features, edges)
        by_group = defaultdict(list)
        for cid, gid in sorted(groups.items()):
            memberships.append({'scenario': scenario, 'case_id': cid, 'homology_group_id': gid})
            by_group[gid].append(cid)
        distribution = []
        for gid, cases in sorted(by_group.items()):
            positive = sum(labels[c] == 1 for c in cases)
            distribution.append({'scenario': scenario, 'homology_group_id': gid,
                                 'case_ids': cases, 'size': len(cases), 'positive': positive,
                                 'conditional_negative': len(cases) - positive})
        component_rows.extend(distribution)
        violations = fold_violations(groups, legacy)
        leaks.extend([{'scenario': scenario, **v} for v in violations])
        summaries.append({'scenario': scenario, 'family_policy': policy, 'metric': metric, 'sequence_view': view,
                          'threshold': threshold, 'components': len(by_group),
                          'negative_components': sum(r['conditional_negative'] > 0 for r in distribution),
                          'mixed_components': sum(r['conditional_negative'] > 0 and r['positive'] > 0
                                                  for r in distribution),
                          'positive': sum(r['positive'] for r in distribution),
                          'conditional_negative': sum(r['conditional_negative'] for r in distribution),
                          'largest_component': max(len(v) for v in by_group.values()),
                          'mandatory_edges': len(mandatory_pairs),
                          'cross_mandatory_sequence_edges': len(edges - mandatory_pairs),
                          'legacy_fold_leaking_components': len(violations)})
        for pair in sorted(edges):
            evidence = [r for r in selected if (r['case_a'], r['case_b']) == pair]
            edge_rows.append({'scenario': scenario, 'case_a': pair[0], 'case_b': pair[1],
                              'mandatory': pair in mandatory_pairs,
                              'sequence_evidence': [{'view': r['sequence_view'], 'metric': metric,
                                                     'value': r[metric]} for r in evidence]})
    return mandatory_all, memberships, component_rows, summaries, edge_rows, leaks


def build(project, out):
    validate_output(project, out)
    selected = load_selected(project)
    from build_features_005 import encode
    expected = encode(selected, read_json(CODE_ROOT / 'data/reviews/005/input/curation.json'))
    for name, rows in zip(['features', 'metadata', 'labels'], expected):
        if read_json(out / (name + '.json')) != rows:
            raise ValueError(f'Stale or modified stage005 {name}; rebuild features first')
    config = read_json(CODE_ROOT / 'configs/stage005/homology.json')
    if Bio.__version__ != config['biopython_version']:
        raise ValueError('Alignment runtime differs from frozen diagnostic configuration')
    features = {r['case_id']: r for r in read_json(out / 'features.json')}
    metadata = {r['case_id']: r for r in read_json(out / 'metadata.json')}
    labels = {r['case_id']: r['model_label'] for r in read_json(out / 'labels.json')}
    if not (set(features) == set(metadata) == set(labels)) or len(features) != 30:
        raise ValueError('Input tables do not cover the same 30 cases')
    families = read_json(CODE_ROOT / 'data/reviews/005/input/families.json')
    pairs = []
    for a, b in itertools.combinations(sorted(features), 2):
        for view, mode in itertools.product(('raw', 'effective'), ('global', 'local')):
            sa, sb = features[a]['seq_' + view], features[b]['seq_' + view]
            pairs.append({'case_a': a, 'case_b': b, 'sequence_view': view, 'mode': mode,
                          'length_a': len(sa), 'length_b': len(sb),
                          **pair_metrics(sa, sb, mode, config)})
    scan = graph_scan(features, metadata, labels, pairs, config, families)
    names = ['mandatory_edges', 'group_membership', 'components', 'connectivity_summary',
             'homology_graph', 'legacy_fold_leaks']
    for name, rows in zip(names, scan):
        write_json(out / (name + '.json'), rows)
        if rows:
            write_tsv(out / (name + '.tsv'), rows)
    write_json(out / 'pairwise.json', pairs); write_tsv(out / 'pairwise.tsv', pairs)
    mandatory_set = {(r['case_a'], r['case_b']) for r in scan[0] if r['family_policy'] == 'parent_family'}
    borderline = []
    for r in pairs:
        if (r['case_a'], r['case_b']) in mandatory_set:
            continue
        local_hit = (r['mode'] == 'local' and r['identity'] >= config['local_diagnostic_identity']
                     and max(r['coverage_a'], r['coverage_b']) >= config['local_diagnostic_short_coverage'])
        global_near = (r['mode'] == 'global' and any(abs(r[m] - t) <= .05
                        for m in config['metrics'] for t in config['thresholds']))
        if local_hit or global_near:
            borderline.append({**r, 'reason': 'local_short_containment_not_graph_edge' if local_hit
                                else 'within_0.05_of_a_diagnostic_global_threshold',
                               'short_sequence_under_15aa': min(r['length_a'], r['length_b']) < 15})
    write_json(out / 'borderline_pairs.json', borderline)
    if borderline:
        write_tsv(out / 'borderline_pairs.tsv', borderline)
    summary = {'assays': 30, 'unordered_pairs': 435, 'alignments': len(pairs),
               'biopython_version': Bio.__version__, 'config': config,
               'unique_raw_sequences': len({f['seq_raw'] for f in features.values()}),
               'unique_effective_sequences': len({f['seq_effective'] for f in features.values()}),
               'alignments_with_multiple_optima': sum(r['multiple_optima'] for r in pairs),
               'family_audit_scope': '15 parent references audited against frozen UniProt/InterPro/Pfam; shared Ig superfamily tested separately',
               'mandatory_only_components': len(set(components(features, mandatory_set).values())),
               'borderline_pair_rows': len(borderline), 'training_ready': False,
               'final_folds': None, 'final_fold_leakage_check': 'not_applicable_no_final_folds',
               'scenario_count': len(scan[3])}
    write_json(out / 'homology_summary.json', summary)
    return summary


if __name__ == '__main__':
    args = arguments(__doc__)
    print(build(args.project, args.out))
