"""No-fit self-checks for source audit, graph limits and immutable inputs."""
import ast
import collections
import copy
import json
import tempfile
import unittest
from pathlib import Path
from common_012 import ROOT, PACKAGE, read, sha, verify, tsv
from review_012 import build, gates, passport
from graph_012 import components, seq_audit

BASE = read(PACKAGE / 'input/baseline.json')
PROJECT = ROOT if (ROOT / 'data/reviews/011').exists() else Path(BASE['project_root'])
POLICY = read(ROOT / 'configs/stage012/review_policy.json')
RESULT = PACKAGE / 'results'


class Stage012(unittest.TestCase):
    def test_01_frozen_inputs(self):
        self.assertEqual(verify(PROJECT), {'frozen_review_files': 358, 'old_code_files': 38, 'release_files': 21})

    def test_02_population(self):
        rows = read(RESULT / 'record_passports.json')
        self.assertEqual(len(rows), 270)
        self.assertEqual(dict(collections.Counter(r['source_identifier'] for r in rows)), POLICY['expected_batch_counts'])
        self.assertEqual(len({(r['source_db'], r['record_id']) for r in rows}), 270)
        self.assertEqual(len({r['sequence'] for r in rows}), 149)

    def test_03_full_queue_retained(self):
        rows = read(RESULT / 'publication_queue_status.json')
        self.assertEqual(len(rows), 25)
        self.assertEqual(sum(r['record_count'] for r in rows), 573)
        self.assertEqual(sum(r['record_count'] for r in rows if r['stage012_status'] == 'not_reviewed_in_012'), 303)

    def test_04_pairing_and_missing_user_row(self):
        rows = read(RESULT / 'paired_catalogue_rows.json')
        self.assertEqual(len(rows), 121)
        missing = [r for r in rows if r['missing_from_user_table']]
        self.assertEqual([(r['sequence'], r['CPAD'], r['WALTZ_DB']) for r in missing], [('STVIDE', 'CPAD_1085', 'WDB_STVIDE_1056')])
        self.assertTrue(all(not r['same_experiment_verified'] for r in rows))

    def test_05_no_source_or_label_promotion(self):
        old = {(r['source_db'], r['record_id']): r for r in read(PROJECT / 'data/reviews/011/results/provenance_records.json')}
        for r in read(RESULT / 'record_passports.json'):
            prior = old[r['source_db'], r['record_id']]
            self.assertEqual([r['source_identifier']], prior['source_identifiers'])
            self.assertEqual(r['sequence'], prior['sequence'])
            self.assertFalse(r['label_changed'])
            self.assertFalse(r['provenance_transferred_from_graph_or_sequence'])

    def test_06_no_window_or_chemistry_imputation(self):
        for r in read(RESULT / 'record_passports.json'):
            for f in ['seq_effective', 'observation_window', 'concentration_value', 'concentration_unit',
                      'pH', 'temperature', 'buffer_salts', 'agitation', 'seeding', 'n_terminus', 'c_terminus']:
                self.assertIsNone(r[f], (r['record_id'], f))
            self.assertFalse(r['arm_window_verified'])
            self.assertTrue(r['conditions_without_imputation'])

    def test_07_gate_positive_and_negative_controls(self):
        keys = ['source_row_and_label_verified', 'assayed_material_verified', 'negative_direct_endpoint_verified',
                'arm_window_verified', 'conditions_without_imputation', 'no_overlap_in_both_contours_verified']
        good = dict.fromkeys(keys, True)
        self.assertTrue(gates(good))
        for key in keys:
            for value in [False, None, 'true', 'available']:
                self.assertFalse(gates({**good, key: value}))
        for row in read(RESULT / 'record_passports.json'):
            self.assertFalse(gates(row))

    def test_08_access_failure_is_not_absence(self):
        sources = {r['source_id']: r for r in read(RESULT / 'source_evidence.json')}
        self.assertIn('full_text_not_retrieved', sources['pmid:8520484']['access'])
        rows = [r for r in read(RESULT / 'record_passports.json') if r['source_identifier'] == 'pmid:8520484']
        self.assertEqual(len(rows), 12)
        self.assertTrue(all(r['decision'] == 'DEFER' and r['exclusion_review_candidate'] for r in rows))
        self.assertFalse(any('missing_in_text' in a['status'] for a in read(RESULT / 'source_access_log.json')))

    def test_09_material_conflict_preserved(self):
        row = next(r for r in read(RESULT / 'record_passports.json') if r['record_id'] == 'CPAD_1505')
        self.assertEqual(row['sequence'], 'GQVEVSKE')
        self.assertIn('GQVEVKSE', row['source_row_locator'])
        self.assertFalse(row['assayed_material_verified'])

    def test_10_transitive_graph_and_contours(self):
        self.assertEqual(components(['old', 'bridge', 'new', 'isolated'], [('old', 'bridge'), ('bridge', 'new')]),
                         [['bridge', 'new', 'old'], ['isolated']])
        nodes = read(RESULT / 'joint_nodes.json')
        self.assertEqual(len(nodes), 342)
        self.assertEqual(sum(n['role'] == 'development' for n in nodes), 30)
        self.assertEqual(sum(n['role'] == 'deferred004' for n in nodes), 34)
        groups = read(PROJECT / 'data/reviews/006/results/group_mapping.json')
        self.assertEqual(len(groups), 30)
        self.assertEqual(len({g['group_primary'] for g in groups}), 15)
        self.assertEqual(len({g['group_conservative_ig'] for g in groups}), 14)
        self.assertEqual(len(read(RESULT / 'joint_pair_audit.json')), 342 * 341 // 2)
        overlap = read(RESULT / 'joint_overlap_audit.json')
        self.assertEqual(collections.Counter(r['contour'] for r in overlap), {'group_primary': 270, 'group_conservative_ig': 270})
        self.assertTrue(all(not r['no_overlap_certified'] for r in overlap))

    def test_11_short_chain_no_alignment(self):
        def fail(*args):
            self.fail('Short chains must not be aligned to create new edges')
        d = seq_audit({'seq_raw': 'STVIIE'}, {'seq_raw': 'STVIDE'}, POLICY['sequence_rule'], {}, fail)
        self.assertFalse(d['diagnostic_sequence_edge'])
        self.assertFalse(d['complete_sequence_audit'])

    def test_12_all_optima_and_thresholds(self):
        def fake(*args):
            return [{'identity': .6, 'coverage_a': .9, 'coverage_b': .9},
                    {'identity': .4, 'coverage_a': .9, 'coverage_b': .9}]
        a = {'seq_raw': 'A' * 15, 'seq_effective': 'A' * 15}
        b = {'seq_raw': 'V' * 15, 'seq_effective': 'V' * 15}
        d = seq_audit(a, b, POLICY['sequence_rule'], {}, fake)
        self.assertTrue(d['ambiguous_alt_optimum_pair'])
        self.assertFalse(d['diagnostic_sequence_edge'])
        def pass_all(*args):
            return [{'identity': .5, 'coverage_a': .8, 'coverage_b': .8}]
        self.assertTrue(seq_audit(a, b, POLICY['sequence_rule'], {}, pass_all)['diagnostic_sequence_edge'])

    def test_13_no_fit_or_model_evaluation(self):
        for file in (ROOT / 'scripts/stage012').glob('*.py'):
            tree = ast.parse(file.read_text())
            for n in ast.walk(tree):
                if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute):
                    self.assertNotIn(n.func.attr, ['fit', 'fit_transform', 'partial_fit', 'predict', 'predict_proba'])
                if isinstance(n, (ast.Import, ast.ImportFrom)):
                    module = n.module if isinstance(n, ast.ImportFrom) else ','.join(a.name for a in n.names)
                    self.assertFalse(any(x in module for x in ['sklearn', 'torch', 'tensorflow', 'stage007']))
        summary = read(RESULT / 'summary.json')
        self.assertFalse(summary['training_ready'])
        self.assertFalse(summary['model_fit_performed'])
        self.assertEqual(summary['new_admissions'], 0)
        self.assertEqual(summary['cohort'], {'experiments': 30, 'positive': 25, 'conditional_negative': 5})
        labels = tsv(PROJECT / 'data/reviews/005/results/labels.tsv')
        self.assertEqual(collections.Counter(r['label'] for r in labels), {'positive': 25, 'conditional_negative': 5})

    def test_14_byte_reproducibility(self):
        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp) / 'rerun'
            build(PROJECT, out)
            expected = {p.name: sha(p) for p in RESULT.iterdir() if p.is_file()}
            actual = {p.name: sha(p) for p in out.iterdir() if p.is_file()}
            self.assertEqual(actual, expected)

    def test_15_no_overwrite(self):
        with self.assertRaises(ValueError):
            build(PROJECT, RESULT)

    def test_16_partial_rows_not_complete_branches(self):
        self.assertEqual(len(read(PACKAGE / 'input/row_annotations.json')), 21)
        for row in read(RESULT / 'branch_journal.json'):
            self.assertFalse(row['verified_experimental_arm'])
            self.assertEqual(len(row['required_review']), 6)
        self.assertEqual(sum(r['records'] for r in read(RESULT / 'branch_journal.json')), 270)


if __name__ == '__main__':
    unittest.main(verbosity=2)
