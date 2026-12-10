"""Deterministic group partitions and full train/test audits; no model training."""
import hashlib
from collections import Counter, defaultdict
from sklearn.model_selection import GroupKFold, LeaveOneGroupOut
from common_006 import ROOT, arguments, read, dump, emit, inputs, protect, import_stage005
from alignments_006 import combine_views


def make_groups(project, data, decisions):
    components = import_stage005(project, 'homology_005').components
    cases = sorted(data['features'])
    if len(decisions) != 435 or len({(r['case_a'], r['case_b']) for r in decisions}) != 435:
        raise ValueError('Missing or duplicated pair decisions')
    sequence = {(r['case_a'], r['case_b']) for r in decisions if r['sequence_homology_edge']}
    if any(r['sequence_homology_edge'] and r['ambiguous_alt_optimum_pair'] for r in decisions):
        raise ValueError('Ambiguous pair cannot introduce an automatic edge')
    groups, summaries, edge_rows = {}, [], []
    for contour, policy in [('group_primary', 'parent_family'), ('group_conservative_ig', 'shared_ig_superfamily')]:
        mandatory = {(r['case_a'], r['case_b']) for r in data['mandatory_edges'] if r['family_policy'] == policy}
        baseline = components(cases, mandatory)
        current = components(cases, mandatory | sequence)
        groups[contour] = current
        summaries.append({'contour': contour, 'family_policy': policy,
                          'baseline_components': len(set(baseline.values())),
                          'final_components': len(set(current.values())),
                          'mandatory_edges': len(mandatory), 'passing_sequence_edges': len(sequence),
                          'novel_pair_edges': len(sequence - mandatory),
                          'bridges_between_baseline_components': sum(baseline[a] != baseline[b] for a, b in sequence)})
        for a, b in sorted(mandatory | sequence):
            edge_rows.append({'contour': contour, 'case_a': a, 'case_b': b,
                              'mandatory_edge': (a, b) in mandatory, 'sequence_edge': (a, b) in sequence,
                              'bridges_baseline_components': baseline[a] != baseline[b]})
    return groups, summaries, edge_rows


def audit_split(train, test, case_ids, own_groups, all_groups, labels):
    train, test, universe = list(train), list(test), set(case_ids)
    if len(train) != len(set(train)) or len(test) != len(set(test)):
        raise ValueError('Duplicated case in a split')
    if not train or not test or set(train) & set(test) or set(train) | set(test) != universe:
        raise ValueError('Train/test partition is incomplete or overlapping')
    shared = sorted({own_groups[c] for c in train} & {own_groups[c] for c in test})
    if shared:
        raise ValueError('Group leakage in the active contour')
    count = lambda rows, y: sum(labels[c] == y for c in rows)
    train_pos, train_neg = count(train, 1), count(train, 0)
    test_pos, test_neg = count(test, 1), count(test, 0)
    if not train_pos or not train_neg:
        raise ValueError('Training partition lacks a class')
    cross = {contour: sorted({values[c] for c in train} & {values[c] for c in test})
             for contour, values in all_groups.items()}
    return {'train_n': len(train), 'test_n': len(test), 'train_positive': train_pos,
            'train_conditional_negative': train_neg, 'test_positive': test_pos,
            'test_conditional_negative': test_neg,
            'train_groups': sorted({own_groups[c] for c in train}),
            'test_groups': sorted({own_groups[c] for c in test}), 'own_group_overlap': shared,
            'primary_group_overlap': cross['group_primary'],
            'conservative_group_overlap': cross['group_conservative_ig'],
            'own_contour_audit_passed': True,
            'roc_auc_eligible': bool(test_pos and test_neg),
            'average_precision_informative': bool(test_pos and test_neg),
            'balanced_accuracy_eligible': bool(test_pos and test_neg),
            'positive_recall_eligible': bool(test_pos),
            'conditional_negative_specificity_eligible': bool(test_neg),
            'test_class_status': 'both_classes' if test_pos and test_neg else
                                 'positive_only' if test_pos else 'conditional_negative_only'}


def build_partitions(case_ids, groups, labels, config):
    cases = sorted(case_ids)
    specs = []
    for contour, group_map in groups.items():
        values = [group_map[c] for c in cases]
        logo = list(LeaveOneGroupOut().split(cases, groups=values))
        kfold = list(GroupKFold(n_splits=config['k_folds'], shuffle=False).split(cases, groups=values))
        negative_groups = {group_map[c] for c in cases if labels[c] == 0}
        longo = [(train, test) for train, test in logo if group_map[cases[int(test[0])]] in negative_groups]
        for mode, partitions in [('LOGO', logo), ('GroupKFold', kfold), ('LONGO', longo)]:
            for fold, (train_indices, test_indices) in enumerate(partitions, 1):
                train = sorted(cases[int(i)] for i in train_indices)
                test = sorted(cases[int(i)] for i in test_indices)
                split_id = f'{contour}:{mode}:{fold:02d}'
                equivalent = 'P-' + hashlib.sha256('\n'.join(test).encode()).hexdigest()[:16]
                specs.append({'split_id': split_id, 'contour': contour, 'protocol': mode,
                              'fold': fold, 'split_equivalence_id': equivalent,
                              'train_case_ids': train, 'test_case_ids': test,
                              **audit_split(train, test, cases, group_map, groups, labels)})
    return specs


def build(project, out):
    protect(project, out); data = inputs(project)
    config = read(ROOT / 'configs/stage006/protocol.json')
    decisions = read(out / 'sequence_edge_decisions.json')
    audit = read(out / 'alignment_audit.json')
    by_pair = defaultdict(list)
    for r in audit:
        if not r['enumeration_complete']:
            raise ValueError('Incomplete optimum audit')
        if r['mode'] == 'global':
            by_pair[(r['case_a'], r['case_b'])].append(r)
    expected = [{'case_a': a, 'case_b': b, **combine_views(rows)} for (a, b), rows in sorted(by_pair.items())]
    if decisions != expected:
        raise ValueError('Stale sequence edge decisions')
    groups, group_summary, graph = make_groups(project, data, decisions)
    labels = {c: r['model_label'] for c, r in data['labels'].items()}
    specs = build_partitions(data['features'], groups, labels, config)
    mapping = []
    for cid in sorted(data['features']):
        m, f = data['metadata'][cid], data['features'][cid]
        mapping.append({'case_id': cid, 'observation_id': m['observation_id'], 'arm_code': m['arm_code'],
                        'label': data['labels'][cid]['label'],
                        **{contour: values[cid] for contour, values in groups.items()},
                        'short_under_15aa': min(len(f['seq_raw']), len(f['seq_effective'])) < 15,
                        'low_complexity_review_flag': m['observation_id'] == '029:hnRNPA1-nonRAC',
                        'chimeric_tagged_construct': bool(f['tag_sequence']),
                        'parent_chch_domain_outside_assay': m['observation_id'].startswith(('9CWW-', '9OYS-')),
                        'window_relation': m['window_relation'], 'endpoint_metadata_only': m['endpoint_type']})
    emit(out, 'group_mapping', mapping); emit(out, 'group_summary', group_summary); emit(out, 'group_graph', graph)
    emit(out, 'split_audit', specs)
    assignments = []
    for spec in specs:
        for role in ['train', 'test']:
            for cid in spec[role + '_case_ids']:
                assignments.append({'split_id': spec['split_id'], 'contour': spec['contour'],
                                    'protocol': spec['protocol'], 'role': role, 'case_id': cid,
                                    'group_id': groups[spec['contour']][cid], 'model_label': labels[cid]})
    emit(out, 'split_assignments', assignments)
    group_reports = []
    for spec in specs:
        for gid in spec['test_groups']:
            cases = [c for c in spec['test_case_ids'] if groups[spec['contour']][c] == gid]
            group_reports.append({'split_id': spec['split_id'], 'contour': spec['contour'],
                                  'protocol': spec['protocol'], 'held_out_group': gid, 'case_ids': cases,
                                  'observations': sorted({data['metadata'][c]['observation_id'] for c in cases}),
                                  'positive': sum(labels[c] == 1 for c in cases),
                                  'conditional_negative': sum(labels[c] == 0 for c in cases),
                                  'prediction_status': 'not_trained_no_predictions'})
    emit(out, 'held_out_group_report', group_reports)
    overview = []
    for contour in groups:
        for mode in config['evaluation_modes']:
            selected = [s for s in specs if s['contour'] == contour and s['protocol'] == mode]
            counts = Counter(c for s in selected for c in s['test_case_ids'])
            if mode != 'LONGO' and (set(counts) != set(labels) or set(counts.values()) != {1}):
                raise ValueError('Invalid OOF coverage')
            if mode == 'LONGO' and len(selected) != 3:
                raise ValueError('Expected three negative groups')
            overview.append({'contour': contour, 'protocol': mode, 'splits': len(selected),
                             'unique_test_cases': len(counts), 'test_appearances': sum(counts.values()),
                             'both_class_test_splits': sum(s['roc_auc_eligible'] for s in selected),
                             'single_class_test_splits': sum(not s['roc_auc_eligible'] for s in selected),
                             'test_positive': sum(labels[c] == 1 for c in counts),
                             'test_conditional_negative': sum(labels[c] == 0 for c in counts),
                             'active_group_leaks': 0,
                             'splits_crossing_conservative_groups': sum(bool(s['conservative_group_overlap']) for s in selected)})
    emit(out, 'protocol_summary', overview)
    contract = {'oof_scope': 'LOGO and GroupKFold separately cover all 30 cases once per contour',
                'longo_scope': 'Only held-out negative groups, including all their positive members',
                'longo_duplicates_logo': True, 'pool_protocols_or_contours_as_independent': False,
                'required_reporting': ['per held-out group', 'per split class counts', 'pooled OOF within one contour/protocol'],
                'undefined_metrics': 'null with reason; never replace by zero',
                'positive_label': 'positive', 'negative_label': 'conditional_negative; not universal nonamyloid',
                'model_selection': 'No choice of protocol by maximum observed performance; any future tuning inside outer train only',
                'preprocessing': 'No fitting on held-out data; no imputation; explicit missing flags and regime categories',
                'metadata_excluded_from_predictors': ['source/PMID/article ID', 'group_id', 'split_id', 'endpoint', 'outcome text'],
                'validation_partition': 'No separate validation set in this stage; future tuning requires grouped inner splits',
                'training_ready': False}
    dump(out / 'evaluation_contract.json', contract)
    summary = {'cases': len(labels), 'positive': sum(labels.values()), 'conditional_negative': len(labels) - sum(labels.values()),
               'split_count': len(specs), 'assignment_count': len(assignments),
               'unique_partitions_across_modes_and_contours': len({s['split_equivalence_id'] for s in specs}),
               'all_active_contour_audits_passed': True, 'split_audit_ready': True,
               'all_train_splits_have_both_classes': True, 'training_ready': False,
               'training_ready_reason': 'Split protocol audited; executable no-imputation model/preprocessing and any inner tuning protocol are not yet specified or tested',
               'features_modified': False, 'model_trained': False, 'legacy_folds_used': False,
               'group_counts': {c: len(set(v.values())) for c, v in groups.items()}}
    dump(out / 'readiness.json', summary)
    return summary


if __name__ == '__main__':
    args = arguments(__doc__); print(build(args.project, args.out))
