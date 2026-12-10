"""Evaluate preregistered small models on frozen grouped outer splits."""
from collections import defaultdict
from common_007 import ROOT, arguments, configuration, digest, dump, emit, inputs, protect, sha
from model_007 import Encoder, PilotModel, validate_feature_contract, predict_from_artifact
from metrics_007 import calculate, pooled


def fit_partition(data, train_ids, model, view, config):
    # This function selects training rows before constructing any fitted object.
    train_ids = sorted(train_ids)
    rows = [data['features'][c] for c in train_ids]
    labels = [data['labels'][c]['model_label'] for c in train_ids]
    return PilotModel(config, model, view).fit(rows, labels, train_ids)


def evaluate(data, config):
    validate_feature_contract(config, data['schema'])
    combinations = [('constant_positive', 'none')] + [(m, v) for m in config['models'] for v in config['views']]
    cache, artifacts, predictions, fit_audit = {}, [], [], []
    for split in data['splits']:
        train, test = split['train_case_ids'], split['test_case_ids']
        contour = split['contour']
        groups = {c: r[contour] for c, r in data['group_mapping'].items()}
        if set(train) & set(test) or set(train) | set(test) != set(data['features']):
            raise ValueError('Invalid outer split')
        if {groups[c] for c in train} & {groups[c] for c in test}:
            raise ValueError('Outer group leakage')
        for model, view in combinations:
            fit_id = 'FIT-' + digest({'model': model, 'view': view, 'train_ids': sorted(train), 'config': config})[:20]
            if fit_id not in cache:
                fitted = fit_partition(data, train, model, view, config)
                cache[fit_id] = fitted
                artifacts.append({'fit_id': fit_id, **fitted.artifact, 'state_sha256': digest(fitted.artifact)})
            fitted = cache[fit_id]
            if set(fitted.artifact['train_case_ids']) != set(train):
                raise ValueError('Fit cache reused across different training populations')
            state_before = digest(fitted.artifact)
            scores, unseen = fitted.predict([data['features'][c] for c in test])
            restored = predict_from_artifact(fitted.artifact, [data['features'][c] for c in test])
            if list(scores) != restored or state_before != digest(fitted.artifact):
                raise ValueError('Portable scoring mismatch or test mutated fitted state')
            fit_audit.append({'split_id': split['split_id'], 'contour': contour, 'protocol': split['protocol'],
                              'model': model, 'view': view, 'fit_id': fit_id,
                              'fit_case_ids': fitted.artifact['train_case_ids'], 'test_case_ids': test,
                              'fit_test_case_overlap': [], 'fit_test_group_overlap': [],
                              'encoder_and_model_fit_scope': 'outer_train_only', 'imputation': 'none',
                              'tuning': False, 'decision_threshold': config['decision_threshold'],
                              'state_sha256_before_test': state_before,
                              'state_sha256_after_test': digest(fitted.artifact),
                              'encoded_feature_count': fitted.artifact.get('n_encoded_features', 0),
                              'numeric_nan_count_train': fitted.artifact.get('numeric_nan_count'),
                              'actual_tree_depth': fitted.artifact.get('actual_depth'),
                              'conservative_group_overlap': split['conservative_group_overlap']})
            for cid, score, unknown in zip(test, scores, unseen):
                predictions.append({'split_id': split['split_id'], 'split_equivalence_id': split['split_equivalence_id'],
                                    'contour': contour, 'protocol': split['protocol'], 'model': model, 'view': view,
                                    'fit_id': fit_id, 'case_id': cid, 'group_id': groups[cid],
                                    'y_true': data['labels'][cid]['model_label'], 'p_positive': float(score),
                                    'predicted_label': int(score >= config['decision_threshold']),
                                    'unseen_categorical_levels': unknown,
                                    'conservative_overlap_in_outer_split': bool(split['conservative_group_overlap'])})
    return artifacts, predictions, fit_audit


def summarize(data, predictions, config):
    threshold = config['decision_threshold']
    grouped, by_split, by_held_group = defaultdict(list), defaultdict(list), defaultdict(list)
    for r in predictions:
        scope = (r['contour'], r['protocol'], r['model'], r['view'])
        grouped[scope].append(r)
        by_split[(r['split_id'], r['model'], r['view'])].append(r)
        by_held_group[(r['split_id'], r['model'], r['view'], r['group_id'])].append(r)
    split_metrics = []
    for (split, model, view), rows in sorted(by_split.items()):
        split_metrics.append({'split_id': split, 'contour': rows[0]['contour'], 'protocol': rows[0]['protocol'],
                              'model': model, 'view': view,
                              **calculate([r['y_true'] for r in rows], [r['p_positive'] for r in rows], threshold)})
    group_metrics = []
    for (split, model, view, gid), rows in sorted(by_held_group.items()):
        group_metrics.append({'split_id': split, 'contour': rows[0]['contour'], 'protocol': rows[0]['protocol'],
                              'model': model, 'view': view, 'held_out_group': gid,
                              'case_ids': [r['case_id'] for r in rows],
                              'observations': sorted({data['metadata'][r['case_id']]['observation_id'] for r in rows}),
                              **calculate([r['y_true'] for r in rows], [r['p_positive'] for r in rows], threshold)})
    aggregate = []
    for (contour, protocol, model, view), rows in sorted(grouped.items()):
        count = len(rows)
        expected = 30 if protocol in ['LOGO', 'GroupKFold'] else 9 if contour == 'group_primary' else 12
        if count != expected:
            raise ValueError('Unexpected OOF coverage')
        gm = [r for r in group_metrics if (r['contour'], r['protocol'], r['model'], r['view']) ==
              (contour, protocol, model, view)]
        recall = [r['positive_recall'] for r in gm if r['positive_recall'] is not None]
        specificity = [r['conditional_negative_specificity'] for r in gm if r['conditional_negative_specificity'] is not None]
        aggregate.append({'contour': contour, 'protocol': protocol, 'model': model, 'view': view,
                          'coverage_scope': 'all_30_cases_oof' if protocol != 'LONGO' else 'negative_groups_only',
                          'held_out_groups': len(gm), 'macro_positive_recall': sum(recall) / len(recall),
                          'macro_conditional_negative_specificity': sum(specificity) / len(specificity),
                          'groups_with_positive': len(recall), 'groups_with_conditional_negative': len(specificity),
                          **pooled(rows, threshold)})
    return split_metrics, group_metrics, aggregate


def comparisons(predictions, aggregate):
    paired = defaultdict(dict)
    for r in predictions:
        key = (r['protocol'], r['model'], r['view'], r['case_id'])
        if r['contour'] in paired[key]:
            raise ValueError('Duplicate prediction within a contour/protocol')
        paired[key][r['contour']] = r
    case_comparison = []
    for (protocol, model, view, cid), rows in sorted(paired.items()):
        if len(rows) == 2:
            a, b = rows['group_primary'], rows['group_conservative_ig']
            case_comparison.append({'protocol': protocol, 'model': model, 'view': view, 'case_id': cid,
                                    'y_true': a['y_true'], 'p_primary': a['p_positive'], 'p_conservative': b['p_positive'],
                                    'score_delta': b['p_positive'] - a['p_positive'],
                                    'decision_changed': a['predicted_label'] != b['predicted_label'],
                                    'primary_split_crosses_ig': a['conservative_overlap_in_outer_split']})
    index = {(r['contour'], r['protocol'], r['model'], r['view']): r for r in aggregate}
    summaries = []
    for protocol, model, view in sorted({(r['protocol'], r['model'], r['view']) for r in aggregate}):
        rows = [r for r in case_comparison if (r['protocol'], r['model'], r['view']) == (protocol, model, view)]
        a = index[('group_primary', protocol, model, view)]; b = index[('group_conservative_ig', protocol, model, view)]
        same_population = protocol != 'LONGO'
        summaries.append({'protocol': protocol, 'model': model, 'view': view,
                          'common_test_cases': len(rows), 'same_aggregate_population': same_population,
                          'decision_changes_on_common_cases': sum(r['decision_changed'] for r in rows),
                          'mean_absolute_score_change': sum(abs(r['score_delta']) for r in rows) / len(rows),
                          'max_absolute_score_change': max(abs(r['score_delta']) for r in rows),
                          'balanced_accuracy_primary': a['balanced_accuracy'], 'balanced_accuracy_conservative': b['balanced_accuracy'],
                          'balanced_accuracy_delta': b['balanced_accuracy'] - a['balanced_accuracy'] if same_population else None,
                          'delta_reason': None if same_population else 'LONGO_positive_population_differs_9_vs_12',
                          'conditional_negative_specificity_primary': a['conditional_negative_specificity'],
                          'conditional_negative_specificity_conservative': b['conditional_negative_specificity']})
    ablation = []
    for row in aggregate:
        if row['model'] == 'constant_positive' or row['view'] == 'full':
            continue
        full = index[(row['contour'], row['protocol'], row['model'], 'full')]
        ablation.append({'contour': row['contour'], 'protocol': row['protocol'], 'model': row['model'],
                         'view': row['view'], 'balanced_accuracy': row['balanced_accuracy'],
                         'full_balanced_accuracy': full['balanced_accuracy'],
                         'balanced_accuracy_difference_from_full': row['balanced_accuracy'] - full['balanced_accuracy'],
                         'conditional_negative_specificity': row['conditional_negative_specificity'],
                         'full_conditional_negative_specificity': full['conditional_negative_specificity'],
                         'purpose': 'predeclared descriptive ablation; not test-based model selection'})
    return case_comparison, summaries, ablation


def projection_collisions(data, config):
    # This is an unfitted descriptor audit, not a feature-selection or fitting step.
    encoder = Encoder(config, 'full'); grouped = defaultdict(list)
    import math
    for cid, row in sorted(data['features'].items()):
        values = []
        for spec in encoder.specs:
            value = encoder.value(row, spec)
            if isinstance(value, float) and math.isnan(value):
                value = None
            values.append([spec['name'], value])
        values.extend([flag, row[flag]] for flag in encoder.flags)
        grouped[digest(values)].append(cid)
    return [{'signature_sha256': signature, 'case_ids': cases,
             'observations': [data['metadata'][c]['observation_id'] for c in cases],
             'positive': sum(data['labels'][c]['model_label'] == 1 for c in cases),
             'conditional_negative': sum(data['labels'][c]['model_label'] == 0 for c in cases),
             'mixed_labels': len({data['labels'][c]['model_label'] for c in cases}) > 1}
            for signature, cases in sorted(grouped.items()) if len(cases) > 1]


def build(project, out):
    protect(project, out); data = inputs(project); config = configuration()
    artifacts, predictions, fit_audit = evaluate(data, config)
    split_metrics, group_metrics, aggregate = summarize(data, predictions, config)
    paired, contour_summary, ablation = comparisons(predictions, aggregate)
    for name, rows in [('predictions', predictions), ('fit_audit', fit_audit), ('split_metrics', split_metrics),
                       ('held_out_group_metrics', group_metrics), ('aggregate_metrics', aggregate),
                       ('paired_contour_predictions', paired), ('contour_comparison', contour_summary),
                       ('feature_group_ablation', ablation)]:
        emit(out, name, rows)
    dump(out / 'model_artifacts.json', artifacts)
    negative, borderline = [], []
    for r in predictions:
        m = data['metadata'][r['case_id']]; g = data['group_mapping'][r['case_id']]
        if r['y_true'] == 0:
            family = 'hCT' if m['observation_id'].startswith('hCT-') else 'hnRNPA1' if 'hnRNPA1' in m['observation_id'] else (
                'SMA+beta2m' if r['contour'] == 'group_conservative_ig' else 'SMA')
            negative.append({**r, 'negative_group': family, 'false_positive': r['predicted_label'] == 1,
                             'observation_id': m['observation_id']})
        flags = []
        if g['short_under_15aa']: flags.append('short_sequence_under_15aa')
        if g['low_complexity_review_flag']: flags.append('hnRNPA1_low_complexity')
        if g['chimeric_tagged_construct']: flags.append('tagged_Ure2_construct')
        if g['parent_chch_domain_outside_assay']: flags.append('CHCH_domain_outside_1_98')
        if g['window_relation'] != 'arm_observation_window': flags.append(g['window_relation'])
        if flags:
            borderline.append({**r, 'observation_id': m['observation_id'], 'interpretation_flags': flags})
    emit(out, 'negative_group_errors', negative); emit(out, 'borderline_case_predictions', borderline)
    usage = []
    for artifact in artifacts:
        if not artifact['estimator_fitted']:
            continue
        for name, group, importance in zip(artifact['encoder']['encoded_features'], artifact['encoder']['feature_groups'],
                                            artifact['feature_importances']):
            usage.append({'fit_id': artifact['fit_id'], 'model': artifact['model'], 'view': artifact['view'],
                          'feature': name, 'feature_group': group, 'train_impurity_importance': importance,
                          'used_in_tree': importance > 0})
    emit(out, 'training_feature_usage', usage)
    emit(out, 'feature_signature_collisions', projection_collisions(data, config),
         ['signature_sha256', 'case_ids', 'observations', 'positive', 'conditional_negative', 'mixed_labels'])
    summary = {'assays': 30, 'positive': 25, 'conditional_negative': 5,
               'outer_splits': len(data['splits']), 'logical_evaluations': len(fit_audit),
               'unique_fit_records': len(artifacts), 'trained_tree_fits': sum(a['estimator_fitted'] for a in artifacts),
               'prediction_rows': len(predictions), 'split_metric_rows': len(split_metrics),
               'group_metric_rows': len(group_metrics), 'aggregate_metric_rows': len(aggregate),
               'raw_compact_descriptors': len(config['features']),
               'encoded_feature_count_range_full': [min(r['encoded_feature_count'] for r in fit_audit if r['view'] == 'full'),
                                                     max(r['encoded_feature_count'] for r in fit_audit if r['view'] == 'full')],
               'hyperparameter_or_threshold_tuning': False, 'imputation': 'none',
               'pipeline_evaluation_completed': True, 'training_ready': False,
               'readiness_reason': 'Exploratory grouped pilot only: 30 assays, three negative families, uncalibrated scores; no deployment model or test-based model selection',
               'final_model_fit_on_all_30': False, 'config_sha256_verified_before_run': True}
    dump(out / 'run_summary.json', summary)
    dump(out / 'predictor_contract.json', {'source': 'stage005/features and feature_schema only',
              'descriptors': config['features'], 'extra_missing_flags': config['extra_missing_flags'],
              'numeric_imputation': 'none', 'missing_only_definition': 'Only explicit stage005 flags; inactive mass/molar scale is not invented as a new missingness flag',
              'values_without_flags_limitation': 'NaN and unknown levels still reveal parameter availability',
              'excluded': ['case_id', 'group_id', 'legacy_fold', 'PMID', 'source', 'outcome text', 'endpoint'],
              'configuration_canonical_json_sha256': digest(config),
              'pipeline_config_file_sha256': sha(ROOT / 'configs/stage007/pipeline.json'),
              'inner_cv': 'not required here: no tuning, calibration, or feature selection'} )
    return summary


if __name__ == '__main__':
    args = arguments(__doc__); print(build(args.project, args.out))
