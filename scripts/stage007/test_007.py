"""Leakage, missingness, metrics and whole-population reproducibility self-checks."""
import argparse
import copy
import json
import math
import tempfile
import unittest
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
from common_007 import ROOT, configuration, digest, inputs, read, verify, protect
from model_007 import Encoder, validate_feature_contract, predict_from_artifact
from metrics_007 import calculate, pooled
import run_007 as run
import report_007 as report

PROJECT = ROOT
RESULTS = ROOT / 'data/reviews/007/results'


class Stage007(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = inputs(PROJECT); cls.config = configuration()
        cls.pred = read(RESULTS / 'predictions.json')
        cls.audit = read(RESULTS / 'fit_audit.json')
        cls.artifacts = read(RESULTS / 'model_artifacts.json')
        cls.index = {r['fit_id']: r for r in cls.artifacts}

    def test_01_frozen_inputs_and_population(self):
        self.assertEqual(verify(PROJECT), {'003': 26, '004': 26, '005': 58, '006': 39})
        self.assertEqual(len(self.data['features']), 30)
        self.assertEqual(Counter(r['model_label'] for r in self.data['labels'].values()), {1: 25, 0: 5})
        self.assertEqual(len({r['observation_id'] for r in self.data['metadata'].values()}), 29)

    def test_02_predictor_allowlist_and_tuning_fail_closed(self):
        validate_feature_contract(self.config, self.data['schema'])
        for field in ['case_id', 'PMID', 'source', 'group_primary', 'endpoint_type', 'model_label']:
            bad = copy.deepcopy(self.config); bad['features'][0]['source'] = field
            with self.assertRaises(ValueError):
                validate_feature_contract(bad, self.data['schema'])
        for key in ['hyperparameter_tuning', 'threshold_tuning', 'calibration']:
            bad = copy.deepcopy(self.config); bad[key] = True
            with self.assertRaises(ValueError):
                validate_feature_contract(bad, self.data['schema'])

    def test_03_source_missingness_and_dimensions_preserved(self):
        f = self.data['features']; rows = list(f.values())
        train = [f[c] for c in self.data['splits'][0]['train_case_ids']]
        encoder = Encoder(self.config, 'full').fit(train); matrix, _ = encoder.transform(rows)
        for j, spec in enumerate(encoder.specs):
            if spec['kind'] != 'numeric' or spec['derive']:
                continue
            col = encoder.names.index(spec['name'])
            for i, row in enumerate(rows):
                source = row[spec['source']]
                if source is None:
                    self.assertTrue(math.isnan(matrix[i, col]))
                else:
                    self.assertEqual(matrix[i, col], float(source))
        for key, n in [('ph', 6), ('temperature_c', 12), ('concentration_value', 5), ('nacl_mm', 13), ('ionic_strength_mm', 30)]:
            self.assertEqual(sum(r[key] is None for r in rows), n)
        for i, row in enumerate(rows):
            mass, molar = row['concentration_mass_mg_ml'], row['concentration_molar_um']
            self.assertFalse(mass is not None and molar is not None)
            if mass is not None or molar is not None:
                self.assertEqual(matrix[i, encoder.names.index('missing::concentration_is_missing')], 0)
        self.assertNotIn('missing::concentration_molar_um', encoder.names)

    def test_04_train_only_vocab_and_unseen_category_control(self):
        split = self.data['splits'][0]
        train = [self.data['features'][c] for c in split['train_case_ids']]
        encoder = Encoder(self.config, 'full').fit(train)
        before = digest(encoder.state())
        test = copy.deepcopy(self.data['features'][split['test_case_ids'][0]])
        test['n_terminus'] = 'HELD_OUT_ONLY_LEVEL'
        matrix, unseen = encoder.transform([test])
        self.assertNotIn('HELD_OUT_ONLY_LEVEL', encoder.categories['n_terminus'])
        self.assertEqual(digest(encoder.state()), before)
        self.assertIn({'feature': 'n_terminus', 'level': 'HELD_OUT_ONLY_LEVEL'}, unseen[0])
        self.assertTrue(all(matrix[0, i] == 0 for i, name in enumerate(encoder.names) if name.startswith('n_terminus=')))

    def test_05_held_out_values_and_labels_cannot_change_fit(self):
        split = next(s for s in self.data['splits'] if s['protocol'] == 'GroupKFold' and s['contour'] == 'group_primary')
        changed = copy.deepcopy(self.data)
        for cid in split['test_case_ids']:
            changed['features'][cid]['ph'] = 1e6
            changed['features'][cid]['n_terminus'] = 'TEST_SENTINEL'
            changed['labels'][cid]['model_label'] = 1 - changed['labels'][cid]['model_label']
        for model in self.config['models']:
            for view in self.config['views']:
                a = run.fit_partition(self.data, split['train_case_ids'], model, view, self.config)
                b = run.fit_partition(changed, split['train_case_ids'], model, view, self.config)
                self.assertEqual(digest(a.artifact), digest(b.artifact))
        train_changed = copy.deepcopy(self.data)
        for cid in split['train_case_ids']:
            train_changed['labels'][cid]['model_label'] = 1 - train_changed['labels'][cid]['model_label']
        a = run.fit_partition(self.data, split['train_case_ids'], 'stump_rule', 'full', self.config)
        b = run.fit_partition(train_changed, split['train_case_ids'], 'stump_rule', 'full', self.config)
        self.assertNotEqual(digest(a.artifact), digest(b.artifact))

    def test_06_every_fit_and_group_boundary(self):
        splits = {r['split_id']: r for r in self.data['splits']}
        self.assertEqual(len(self.audit), 495)
        for row in self.audit:
            s = splits[row['split_id']]; artifact = self.index[row['fit_id']]
            self.assertEqual(set(row['fit_case_ids']), set(s['train_case_ids']))
            self.assertEqual(set(artifact['train_case_ids']), set(s['train_case_ids']))
            self.assertFalse(set(row['fit_case_ids']) & set(s['test_case_ids']))
            train_groups = {self.data['group_mapping'][c][s['contour']] for c in row['fit_case_ids']}
            test_groups = {self.data['group_mapping'][c][s['contour']] for c in s['test_case_ids']}
            self.assertFalse(train_groups & test_groups)
            self.assertEqual(row['state_sha256_before_test'], row['state_sha256_after_test'])
            self.assertFalse(row['tuning']); self.assertEqual(row['imputation'], 'none')
            self.assertEqual(row['decision_threshold'], .5)

    def test_07_all_fitted_vocabularies_use_train_only(self):
        for artifact in self.artifacts:
            if not artifact['estimator_fitted']:
                continue
            rows = [self.data['features'][c] for c in artifact['train_case_ids']]
            enc = Encoder(self.config, artifact['view']).fit(rows)
            self.assertEqual(enc.state(), artifact['encoder'])
            self.assertLessEqual(artifact['actual_depth'], self.config['models'][artifact['model']]['max_depth'])
            for node in artifact['nodes']:
                if node['is_leaf']:
                    self.assertGreaterEqual(node['n_train_samples'], 3)
            json.dumps(artifact, allow_nan=False)

    def test_08_portable_model_reconstructs_all_predictions(self):
        by_fit = defaultdict(list)
        for r in self.pred:
            by_fit[r['fit_id']].append(r)
        for fid, rows in by_fit.items():
            probabilities = predict_from_artifact(self.index[fid], [self.data['features'][r['case_id']] for r in rows])
            self.assertEqual(probabilities, [r['p_positive'] for r in rows])
            self.assertEqual([int(p >= .5) for p in probabilities], [r['predicted_label'] for r in rows])

    def test_09_ablation_is_explicit(self):
        for a in self.artifacts:
            if not a['estimator_fitted']:
                continue
            groups = set(a['encoder']['feature_groups'])
            if a['view'] == 'missing_only':
                self.assertEqual(groups, {'missing_indicators'})
                self.assertEqual(a['encoder']['specifications'], [])
            if a['view'] == 'values_without_explicit_missing_flags':
                self.assertNotIn('missing_indicators', groups)
                self.assertEqual(a['encoder']['missing_flags'], [])
            if a['view'] in ['conditions', 'chemistry_sequence']:
                self.assertLessEqual(groups, {a['view'], 'missing_indicators'})
        collisions = run.projection_collisions(self.data, self.config)
        self.assertEqual(collisions, read(RESULTS / 'feature_signature_collisions.json'))
        self.assertEqual(sum(r['mixed_labels'] for r in collisions), 2)

    def test_10_single_class_metrics_are_null_with_reason(self):
        for labels in [[1, 1], [0, 0]]:
            m = calculate(labels, [.2, .8])
            for metric in ['roc_auc', 'pr_auc', 'average_precision', 'balanced_accuracy']:
                self.assertIsNone(m[metric]); self.assertEqual(m[metric + '_reason'], 'single_class_test_set')
            self.assertEqual(m['positive_recall'] if labels[0] else m['conditional_negative_specificity'], .5)
        for name in ['split_metrics', 'held_out_group_metrics']:
            for r in read(RESULTS / (name + '.json')):
                if not r['positive'] or not r['conditional_negative']:
                    for metric in ['roc_auc', 'pr_auc', 'average_precision', 'balanced_accuracy']:
                        self.assertIsNone(r[metric]); self.assertEqual(r[metric + '_reason'], 'single_class_test_set')

    def test_11_metric_controls_perfect_inverse_and_tied(self):
        m = calculate([0, 1], [0, 1])
        self.assertEqual((m['roc_auc'], m['pr_auc'], m['average_precision'], m['balanced_accuracy']), (1, 1, 1, 1))
        m = calculate([0, 1], [1, 0]); self.assertEqual(m['roc_auc'], 0); self.assertEqual(m['balanced_accuracy'], 0)
        m = calculate([0, 1], [.5, .5]); self.assertEqual(m['roc_auc'], .5); self.assertEqual(m['tp'], 1); self.assertEqual(m['fp'], 1)
        self.assertEqual(m['average_precision'], .5); self.assertEqual(m['pr_auc'], .75)
        for scores in [[float('nan'), .5], [1.01, .5]]:
            with self.assertRaises(ValueError): calculate([0, 1], scores)

    def test_12_aggregate_metrics_independent_recalculation(self):
        grouped = defaultdict(list)
        for r in self.pred:
            grouped[(r['contour'], r['protocol'], r['model'], r['view'])].append(r)
        for row in read(RESULTS / 'aggregate_metrics.json'):
            rows = grouped[tuple(row[k] for k in ['contour', 'protocol', 'model', 'view'])]
            pos = [r['p_positive'] for r in rows if r['y_true'] == 1]
            neg = [r['p_positive'] for r in rows if r['y_true'] == 0]
            roc = sum((p > n) + .5 * (p == n) for p in pos for n in neg) / (len(pos) * len(neg))
            self.assertAlmostEqual(row['roc_auc'], roc)
            recall = sum(p >= .5 for p in pos) / len(pos); specificity = sum(p < .5 for p in neg) / len(neg)
            self.assertEqual(row['positive_recall'], recall); self.assertEqual(row['conditional_negative_specificity'], specificity)
            self.assertEqual(row['balanced_accuracy'], (recall + specificity) / 2)
            by_score = defaultdict(list)
            for r in rows: by_score[r['p_positive']].append(r['y_true'])
            seen = tp = 0; old_recall = 0; old_precision = 1; ap = pr = 0
            for score in sorted(by_score, reverse=True):
                seen += len(by_score[score]); tp += sum(by_score[score])
                rc, precision = tp / len(pos), tp / seen
                ap += (rc - old_recall) * precision
                pr += (rc - old_recall) * (precision + old_precision) / 2
                old_recall, old_precision = rc, precision
            self.assertAlmostEqual(row['average_precision'], ap); self.assertAlmostEqual(row['pr_auc'], pr)

    def test_13_no_pooling_repeated_protocols_or_contours(self):
        for key in ['contour', 'protocol', 'model', 'view']:
            a = copy.deepcopy(self.pred[0]); b = copy.deepcopy(self.pred[1]); b[key] = 'OTHER'
            with self.assertRaises(ValueError): pooled([a, b])
        with self.assertRaises(ValueError): pooled([self.pred[0], self.pred[0]])

    def test_14_complete_oof_and_longo_negative_groups(self):
        self.assertEqual(len(self.pred), 1551)
        grouped = defaultdict(list)
        for r in self.pred:
            grouped[(r['contour'], r['protocol'], r['model'], r['view'])].append(r)
        self.assertEqual(len(grouped), 66)
        negatives = {c for c, r in self.data['labels'].items() if r['model_label'] == 0}
        for (contour, protocol, model, view), rows in grouped.items():
            self.assertEqual(len({r['case_id'] for r in rows}), len(rows))
            self.assertEqual({r['case_id'] for r in rows if r['y_true'] == 0}, negatives)
            if protocol != 'LONGO': self.assertEqual(len(rows), 30)
            else: self.assertEqual(len(rows), 9 if contour == 'group_primary' else 12)

    def test_15_shared_partition_cache_is_not_independent_evidence(self):
        self.assertEqual(len(self.artifacts), 264)
        self.assertEqual(sum(a['estimator_fitted'] for a in self.artifacts), 240)
        seen = {}
        for a in self.artifacts:
            key = (a['model'], a['view'], tuple(a['train_case_ids']))
            self.assertNotIn(key, seen); seen[key] = a['fit_id']
        keyed = defaultdict(list)
        for r in self.pred: keyed[(r['fit_id'], r['case_id'])].append(r['p_positive'])
        self.assertTrue(any(len(v) > 1 for v in keyed.values()))
        self.assertTrue(all(len(set(v)) == 1 for v in keyed.values()))

    def test_16_interpretation_flags_and_cross_contour_report(self):
        rows = read(RESULTS / 'borderline_case_predictions.json')
        flags = {f for r in rows for f in r['interpretation_flags']}
        self.assertTrue({'short_sequence_under_15aa', 'hnRNPA1_low_complexity', 'tagged_Ure2_construct',
                         'CHCH_domain_outside_1_98', 'approximate_age_at_grid_preparation',
                         'incubation_for_structural_preparation'} <= flags)
        for r in read(RESULTS / 'contour_comparison.json'):
            if r['protocol'] == 'LONGO':
                self.assertIsNone(r['balanced_accuracy_delta']); self.assertFalse(r['same_aggregate_population'])
        self.assertTrue(any(r['conservative_overlap_in_outer_split'] for r in self.pred))
        self.assertFalse(any(r['conservative_overlap_in_outer_split'] for r in self.pred if r['contour'] == 'group_conservative_ig'))

    def test_17_readiness_and_frozen_output_guard(self):
        s = read(RESULTS / 'run_summary.json')
        self.assertTrue(s['pipeline_evaluation_completed']); self.assertFalse(s['training_ready'])
        self.assertFalse(s['final_model_fit_on_all_30']); self.assertFalse(s['hyperparameter_or_threshold_tuning'])
        for stage in ['003', '004', '005', '006']:
            with self.assertRaises(ValueError): protect(PROJECT, PROJECT / 'data/reviews' / stage / 'results')

    def test_18_full_rebuild_reproducibility(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / 'results'; run.build(PROJECT, out)
            report.build(out)
            for file in sorted(out.iterdir()):
                self.assertEqual(file.read_bytes(), (RESULTS / file.name).read_bytes(), file.name)
            self.assertEqual((out.parent / 'README.md').read_bytes(), (RESULTS.parent / 'README.md').read_bytes())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project', type=Path, default=ROOT)
    parser.add_argument('--results', type=Path, default=RESULTS)
    args = parser.parse_args(); PROJECT, RESULTS = args.project, args.results
    unittest.main(argv=['test_007.py'], verbosity=2)
