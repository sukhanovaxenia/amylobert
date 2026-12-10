"""Full population, exhaustive alignment and split self-checks for stage 006."""
import argparse
import copy
import itertools
import tempfile
import unittest
from collections import Counter, defaultdict
from pathlib import Path
from Bio.Align import substitution_matrices
from common_006 import ROOT, read, inputs, verify, protect, check_manifest, sha
import alignments_006 as aa
import splits_006 as ss
import report_006 as rr

PROJECT = ROOT
RESULTS = ROOT / 'data/reviews/006/results'


class Stage006(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = inputs(PROJECT)
        cls.config = read(ROOT / 'configs/stage006/protocol.json')
        cls.ac = read(PROJECT / 'configs/stage005/homology.json')
        cls.audit = read(RESULTS / 'alignment_audit.json')
        cls.optima = read(RESULTS / 'optimal_alignments.json')
        cls.decisions = read(RESULTS / 'sequence_edge_decisions.json')
        cls.groups, cls.gs, _ = ss.make_groups(PROJECT, cls.data, cls.decisions)
        cls.labels = {c: r['model_label'] for c, r in cls.data['labels'].items()}
        cls.splits = read(RESULTS / 'split_audit.json')

    def test_01_frozen_inputs_and_population(self):
        self.assertEqual(verify(PROJECT), {'003': 26, '004': 26, '005': 58})
        self.assertEqual(len(self.data['features']), 30)
        self.assertEqual(Counter(self.labels.values()), {1: 25, 0: 5})
        self.assertEqual(len({r['observation_id'] for r in self.data['metadata'].values()}), 29)

    def test_02_checksum_negative_control(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp); (p / 'data').write_text('a')
            (p / 'SHA256SUMS').write_text(sha(p / 'data') + '  data\n')
            digest = sha(p / 'SHA256SUMS'); self.assertEqual(check_manifest(p, digest), 1)
            (p / 'data').write_text('b')
            with self.assertRaises(ValueError):
                check_manifest(p, digest)

    def test_03_full_pair_and_optimum_coverage(self):
        keys = {(r['case_a'], r['case_b'], r['sequence_view'], r['mode']) for r in self.audit}
        expected = {(a, b, v, m) for a, b in itertools.combinations(sorted(self.labels), 2)
                    for v in ['raw', 'effective'] for m in ['global', 'local']}
        self.assertEqual(keys, expected); self.assertEqual(len(self.audit), 1740)
        counts = Counter((r['case_a'], r['case_b'], r['sequence_view'], r['mode']) for r in self.optima)
        for r in self.audit:
            key = tuple(r[k] for k in ['case_a', 'case_b', 'sequence_view', 'mode'])
            self.assertEqual(counts[key], r['optimal_count'])
            self.assertTrue(r['enumeration_complete'])
        self.assertEqual(sum(r['optimal_count'] > 1 for r in self.audit), 514)
        self.assertEqual(len(self.optima), 4386)
        self.assertEqual(sum(r['optimal_count'] == 0 for r in self.audit), 14)

    def test_04_independent_alignment_score_and_ranges(self):
        matrix = substitution_matrices.load('BLOSUM62')
        by_key = defaultdict(list)
        for r in self.optima:
            a, b = r['aligned_a'], r['aligned_b']; score = 0.0; gap_side = None
            pairs = 0; matches = 0
            for x, y in zip(a, b):
                self.assertFalse(x == y == '-')
                if x == '-' or y == '-':
                    side = 'a' if x == '-' else 'b'
                    score += -.5 if gap_side == side else -10
                    gap_side = side
                else:
                    score += matrix[x, y]; gap_side = None; pairs += 1; matches += x == y
            self.assertEqual(score, r['score'])
            self.assertEqual(matches / len(a), r['identity'])
            self.assertEqual(pairs / len(self.data['features'][r['case_a']]['seq_' + r['sequence_view']]), r['coverage_a'])
            self.assertEqual(pairs / len(self.data['features'][r['case_b']]['seq_' + r['sequence_view']]), r['coverage_b'])
            by_key[tuple(r[k] for k in ['case_a', 'case_b', 'sequence_view', 'mode'])].append(r)
        for r in self.audit:
            opts = by_key[tuple(r[k] for k in ['case_a', 'case_b', 'sequence_view', 'mode'])]
            if opts:
                self.assertEqual(len({o['score'] for o in opts}), 1)
                for metric in ['identity', 'similarity', 'coverage_a', 'coverage_b']:
                    self.assertEqual(r[metric + '_min'], min(o[metric] for o in opts))
                    self.assertEqual(r[metric + '_max'], max(o[metric] for o in opts))

    def test_05_threshold_boundaries_and_consistency(self):
        for key, value in {'min_seq_len': 15, 'min_coverage_both': .8, 'min_global_identity': .5,
                           'use_similarity_for_edges': False, 'require_alt_optimum_consistency': True,
                           'k_folds': 5, 'shuffle': False, 'all_optima_required': True}.items():
            self.assertEqual(self.config[key], value)
        good = {'identity': .5, 'coverage_a': .8, 'coverage_b': .8}
        self.assertTrue(aa.threshold_pass(good, self.config))
        for key in good:
            bad = dict(good); bad[key] -= .0001
            self.assertFalse(aa.threshold_pass(bad, self.config))
        rows = [{'sequence_view': v, 'all_optima_pass_filter': True,
                 'ambiguous_alt_optimum_pair': False} for v in ['raw', 'effective']]
        self.assertTrue(aa.combine_views(rows)['sequence_homology_edge'])
        rows[0]['ambiguous_alt_optimum_pair'] = True
        self.assertFalse(aa.combine_views(rows)['sequence_homology_edge'])
        with self.assertRaises(ValueError):
            aa.combine_views(rows[:1])

    def test_06_cap_is_fail_closed(self):
        config = {**self.config, 'enumeration_safety_cap': 0}
        with self.assertRaises(ValueError):
            aa.all_optima('ACDE', 'ACDE', 'global', self.ac, config)
        self.assertEqual(len(aa.all_optima('W', 'D', 'local', self.ac, self.config)), 0)

    def test_07_short_sequences_never_add_alignment_edges(self):
        for r in self.audit:
            if min(r['length_a'], r['length_b']) < 15 or r['mode'] != 'global':
                self.assertFalse(r['all_optima_pass_filter'])
                self.assertFalse(r['ambiguous_alt_optimum_pair'])
        for r in self.decisions:
            if r['sequence_homology_edge']:
                self.assertFalse(r['ambiguous_alt_optimum_pair'])

    def test_08_filter_recomputed_for_every_optimum(self):
        grouped = defaultdict(list)
        for r in self.optima:
            grouped[tuple(r[k] for k in ['case_a', 'case_b', 'sequence_view', 'mode'])].append(r)
        for r in self.audit:
            opts = grouped[tuple(r[k] for k in ['case_a', 'case_b', 'sequence_view', 'mode'])]
            passes = [o['identity'] >= .5 and min(o['coverage_a'], o['coverage_b']) >= .8 for o in opts]
            eligible = r['mode'] == 'global' and min(r['length_a'], r['length_b']) >= 15
            self.assertEqual(r['all_optima_pass_filter'], bool(opts) and all(passes) and eligible)
            self.assertEqual(r['ambiguous_alt_optimum_pair'], eligible and any(passes) and not all(passes))

    def test_09_groups_and_no_new_edges(self):
        self.assertEqual({k: len(set(v.values())) for k, v in self.groups.items()},
                         {'group_primary': 15, 'group_conservative_ig': 14})
        self.assertEqual(sum(r['sequence_homology_edge'] for r in self.decisions), 5)
        for s in self.gs:
            self.assertEqual(s['novel_pair_edges'], 0)
            self.assertEqual(s['bridges_between_baseline_components'], 0)
        old = read(PROJECT / 'data/reviews/005/results/group_membership.json')
        for contour, policy in [('group_primary', 'parent_family'), ('group_conservative_ig', 'shared_ig_superfamily')]:
            expected = {r['case_id']: r['homology_group_id'] for r in old
                        if r['scenario'] == policy + '_identity_union_1.00'}
            self.assertEqual(self.groups[contour], expected)

    def test_10_every_split_and_assignment(self):
        self.assertEqual(len(self.splits), 45)
        assignments = read(RESULTS / 'split_assignments.json')
        self.assertEqual(len(assignments), 1350)
        for r in self.splits:
            audited = ss.audit_split(r['train_case_ids'], r['test_case_ids'], self.labels,
                                     self.groups[r['contour']], self.groups, self.labels)
            for k, v in audited.items():
                self.assertEqual(r[k], v)
            rows = [x for x in assignments if x['split_id'] == r['split_id']]
            self.assertEqual(len(rows), 30)
            self.assertEqual({x['case_id'] for x in rows}, set(self.labels))
            for role in ['train', 'test']:
                self.assertEqual({x['case_id'] for x in rows if x['role'] == role}, set(r[role + '_case_ids']))

    def test_11_leakage_and_incomplete_partition_negative_controls(self):
        r = next(s for s in self.splits if s['protocol'] == 'LOGO' and len(s['test_case_ids']) > 1)
        train, test = list(r['train_case_ids']), list(r['test_case_ids'])
        moved = test.pop(); train.append(moved)
        with self.assertRaises(ValueError):
            ss.audit_split(train, test, self.labels, self.groups[r['contour']], self.groups, self.labels)
        with self.assertRaises(ValueError):
            ss.audit_split(r['train_case_ids'][:-1], r['test_case_ids'], self.labels,
                           self.groups[r['contour']], self.groups, self.labels)
        with self.assertRaises(ValueError):
            ss.audit_split(r['train_case_ids'] + [r['test_case_ids'][0]], r['test_case_ids'],
                           self.labels, self.groups[r['contour']], self.groups, self.labels)

    def test_12_ure2_never_split(self):
        ure = {c for c, m in self.data['metadata'].items() if m['observation_id'] == 'Ure2-1-354'}
        self.assertEqual(len(ure), 2)
        for r in self.splits:
            self.assertIn(len(ure & set(r['test_case_ids'])), [0, 2])

    def test_13_oof_coverage_and_longo(self):
        for contour in self.groups:
            for mode in ['LOGO', 'GroupKFold']:
                rows = [r for r in self.splits if r['contour'] == contour and r['protocol'] == mode]
                self.assertEqual(Counter(c for r in rows for c in r['test_case_ids']), Counter(self.labels.keys()))
            longo = [r for r in self.splits if r['contour'] == contour and r['protocol'] == 'LONGO']
            self.assertEqual(len(longo), 3)
            neg = [c for r in longo for c in r['test_case_ids'] if self.labels[c] == 0]
            self.assertEqual(Counter(neg), Counter(c for c, y in self.labels.items() if y == 0))
            logo = [r for r in self.splits if r['contour'] == contour and r['protocol'] == 'LOGO']
            for r in longo:
                self.assertIn(r['test_case_ids'], [s['test_case_ids'] for s in logo])
                self.assertGreater(r['test_conditional_negative'], 0)

    def test_14_cross_contour_audit_is_explicit(self):
        for r in self.splits:
            self.assertFalse(r['primary_group_overlap'])
            if r['contour'] == 'group_conservative_ig':
                self.assertFalse(r['conservative_group_overlap'])
        self.assertEqual(sum(bool(r['conservative_group_overlap']) for r in self.splits), 5)

    def test_15_groupkfold_not_label_selected_and_case_order_stable(self):
        flipped = {c: 1 - y for c, y in self.labels.items()}
        other = ss.build_partitions(list(reversed(sorted(self.labels))), self.groups, flipped, self.config)
        for r in self.splits:
            if r['protocol'] in ['LOGO', 'GroupKFold']:
                match = next(x for x in other if x['split_id'] == r['split_id'])
                self.assertEqual(r['test_case_ids'], match['test_case_ids'])
                self.assertEqual(r['train_case_ids'], match['train_case_ids'])

    def test_16_single_class_metrics_not_claimed(self):
        for r in self.splits:
            both = r['test_positive'] > 0 and r['test_conditional_negative'] > 0
            self.assertEqual(r['roc_auc_eligible'], both)
            self.assertEqual(r['balanced_accuracy_eligible'], both)
            self.assertGreater(r['train_positive'], 0)
            self.assertGreater(r['train_conditional_negative'], 0)
        self.assertTrue(any(r['test_class_status'] == 'conditional_negative_only' for r in self.splits))

    def test_17_frozen_features_and_metadata_boundaries(self):
        f = self.data['features']
        forbidden = {'group_id', 'split_id', 'pmid', 'source', 'endpoint_type', 'model_label', 'legacy_fold'}
        for row in f.values():
            self.assertFalse(set(row) & forbidden)
        for key, expected in [('ph', 6), ('temperature_c', 12), ('concentration_value', 5),
                              ('nacl_mm', 13), ('ionic_strength_mm', 30)]:
            self.assertEqual(sum(r[key] is None for r in f.values()), expected)
        ready = read(RESULTS / 'readiness.json')
        self.assertTrue(ready['split_audit_ready'])
        self.assertFalse(ready['training_ready']); self.assertFalse(ready['model_trained'])

    def test_18_frozen_output_guard(self):
        for stage in ['003', '004', '005']:
            with self.assertRaises(ValueError):
                protect(PROJECT, PROJECT / 'data/reviews' / stage / 'results')

    def test_19_full_rebuild_reproducibility(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / 'results'
            aa.build(PROJECT, out); ss.build(PROJECT, out); rr.build(out)
            for file in sorted(out.iterdir()):
                self.assertEqual(file.read_bytes(), (RESULTS / file.name).read_bytes(), file.name)
            self.assertEqual((out.parent / 'README.md').read_bytes(), (RESULTS.parent / 'README.md').read_bytes())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project', type=Path, default=ROOT)
    parser.add_argument('--results', type=Path, default=RESULTS)
    args = parser.parse_args(); PROJECT, RESULTS = args.project, args.results
    unittest.main(argv=['test_006.py'], verbosity=2)
