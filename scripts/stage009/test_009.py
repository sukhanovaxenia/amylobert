"""No-fit self-checks for009 provenance, missingness, grouping and frozen inputs."""
import copy
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

os.environ['PYTHONDONTWRITEBYTECODE'] = '1'
import audit_009 as a
PROJECT = Path(os.environ.get('AMYLOBERT_PROJECT', a.read(a.PACKAGE / 'input/baseline.json')['project_root']))
sys.path.insert(0, str(PROJECT / 'scripts/stage006'))
from alignments_006 import all_optima


class Stage009(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.out = Path(cls.tmp.name) / 'results'
        cls.summary = a.build(PROJECT, cls.out)
        cls.passports = a.read(a.PACKAGE / 'input/passports.json')
        cls.rule = a.read(a.ROOT / 'configs/stage009/review_policy.json')['sequence_rule']
        cls.ac = a.read(PROJECT / 'configs/stage005/homology.json')

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_frozen_inputs(self):
        self.assertEqual(a.verify(PROJECT), {'frozen_review_files': 263, 'old_code_files': 26, 'release_files': 21})

    def test_integrity_failure_is_detected(self):
        original = a.sha
        baseline = a.read(a.PACKAGE / 'input/baseline.json')
        for key in ['frozen_review_files_sha256', 'old_code_sha256']:
            target = PROJECT / next(iter(baseline[key]))
            with patch.object(a, 'sha', side_effect=lambda p: 'bad' if Path(p) == target else original(p)):
                with self.assertRaises(ValueError): a.verify(PROJECT)

    def test_package_and_project_manifests(self):
        for name, root in [('SHA256SUMS', a.PACKAGE), ('PROJECT_SHA256SUMS', a.ROOT)]:
            manifest = a.PACKAGE / name
            if manifest.exists():
                for line in manifest.read_text().splitlines():
                    expected, rel = line.split('  ', 1)
                    self.assertEqual(a.sha(root / rel), expected, rel)

    def test_population_and_readiness(self):
        s = self.summary
        self.assertEqual((s['cohort_n'], s['positive'], s['conditional_negative']), (30, 25, 5))
        self.assertEqual(s['new_admissions'], 0)
        self.assertFalse(s['training_ready']); self.assertFalse(s['model_fit_performed'])
        groups = a.read(PROJECT / 'data/reviews/006/results/group_mapping.json')
        ure = [x for x in groups if 'Ure2' in x['observation_id'] or x['arm_code'] in ['SP', 'EX']]
        self.assertEqual({x['arm_code'] for x in ure}, {'SP', 'EX'})

    def test_admission_controls(self):
        alpha = next(x for x in self.passports if x['source_id'] == 'CASEIN2015')
        self.assertEqual(a.admission(alpha)['decision'], 'DEFER')
        fixture = copy.deepcopy(alpha)
        fixture.update(material_resolved_for_single_sequence=True, seq_raw='ACDE', seq_effective='ACDE')
        self.assertEqual(a.admission(fixture)['decision'], 'ELIGIBLE_FOR_REVIEW')
        for gate in ['negative_direct_endpoint', 'same_arm_verified', 'window_linked_to_arm']:
            broken = copy.deepcopy(fixture); broken['fields'][gate]['value'] = None
            self.assertEqual(a.admission(broken)['decision'], 'DEFER')

    def test_alpha_window_and_preparation_separation(self):
        f = next(x for x in self.passports if x['source_id'] == 'CASEIN2015')['fields']
        self.assertEqual(f['obs_time_h']['value'], 24)
        self.assertEqual((f['concentration_value']['value'], f['concentration_unit']['value']), (10, 'mg/mL'))
        self.assertEqual(f['hcl_titrant_stock_molar']['value'], 1)
        self.assertIsNone(f['final_hcl_molar']['value'])
        self.assertIsNone(f['sample_agitation_rpm']['value'])
        self.assertEqual(f['apparatus_plate_rpm']['value'], 300)
        self.assertNotIn('glycerol', f['sample_solvent']['value'])
        self.assertIsNone(f['seeding']['value']); self.assertIsNone(f['nacl']['value'])

    def test_sb_missing_not_imputed(self):
        p = next(x for x in self.passports if x['source_id'] == 'SB2016')
        for k in ['obs_time_h', 'temperature_c', 'concentration_value', 'negative_direct_endpoint']:
            self.assertIsNone(p['fields'][k]['value']); self.assertTrue(p['fields'][k]['is_missing'])
        self.assertEqual(p['fields']['ph']['value'], 2)
        for p in self.passports:
            self.assertIsNone(p['seq_raw']); self.assertIsNone(p['seq_effective'])
            for v in p['fields'].values():self.assertEqual(v['is_missing'], v['value'] is None)

    def test_pair_coverage_unknown_is_not_false(self):
        rows = a.read(self.out / 'pair_audit.json')
        self.assertEqual(len(rows), 496)
        new = [r for r in rows if r['basis'].startswith('new_pair')]
        self.assertEqual(len(new), 61)
        self.assertEqual(sum(len(r['views']) for r in new), 122)
        self.assertTrue(all(r['sequence_homology_edge'] is None for r in new))
        self.assertTrue(all(v['optima'] is None for r in new for v in r['views']))

    def test_actual_sequence_rule_and_short_strings(self):
        def seq(s):return {'seq_raw': s, 'seq_effective': s}
        d = a.sequence_decision(seq('ACDEFGHIKLMNPQRSTVWY'), seq('ACDEFGHIKLMNPQRSTVWY'), self.rule, self.ac, all_optima)
        self.assertTrue(d['sequence_homology_edge'])
        short = a.sequence_decision(seq('DFNKF'), seq('DFNKF'), self.rule, self.ac, all_optima)
        self.assertFalse(short['sequence_homology_edge']); self.assertTrue(short['identical_sequence_edge'])
        unrelated = a.sequence_decision(seq('A' * 20), seq('W' * 20), self.rule, self.ac, all_optima)
        self.assertFalse(unrelated['sequence_homology_edge'])

    def test_alternative_optima_and_coverage_control(self):
        s = {'seq_raw': 'A' * 20, 'seq_effective': 'A' * 20}
        def alternatives(*args):return [dict(identity=.6, coverage_a=.9, coverage_b=.9), dict(identity=.49, coverage_a=.9, coverage_b=.9)]
        d = a.sequence_decision(s, s, self.rule, self.ac, alternatives)
        self.assertTrue(d['ambiguous_alt_optimum_pair']); self.assertFalse(d['sequence_homology_edge'])
        def low_coverage(*args):return [dict(identity=.9, coverage_a=.79, coverage_b=1.)]
        self.assertFalse(a.sequence_decision(s, s, self.rule, self.ac, low_coverage)['sequence_homology_edge'])

    def test_transitive_article_parent_bridge(self):
        rows = a.read(self.out / 'candidate_independence.json')
        for contour in ['group_primary', 'group_conservative_ig']:
            alpha = next(r for r in rows if r['candidate_id'].endswith('alpha-caseins-acid') and r['scope'].startswith('with_') and r['contour'] == contour)
            self.assertIn('CTX:BLG', alpha['component_members'])
            self.assertEqual(len(alpha['old_cases_reached']), 1)
            self.assertFalse(alpha['no_old_component_overlap'])
            sb = next(r for r in rows if r['candidate_id'].endswith('SB-pH2') and r['scope'].startswith('with_') and r['contour'] == contour)
            self.assertIsNone(sb['no_old_component_overlap'])
            self.assertIn('CTX:SB-pH10', sb['component_members'])
        counts = [r['known_edge_components'] for r in a.read(self.out / 'components.json')]
        self.assertEqual(counts, [17, 16, 16, 15])

    def test_provenance_only_edges_do_not_merge(self):
        nodes = ['a', 'context', 'old']
        self.assertEqual(len(a.components(nodes, [{'a': 'a', 'b': 'context'}, {'a': 'context', 'b': 'old'}])), 1)
        self.assertEqual(a.relations({'pmids': ['1']}, {'pmids': ['2']}), [])
        self.assertEqual(a.relations({'family_keys': ['alpha_casein']}, {'family_keys': ['beta_lactoglobulin']}), [])

    def test_release_links_not_assay_sequence_substitutions(self):
        lookup = a.read(self.out / 'release_lookup.json')
        self.assertEqual((lookup['records_scanned'], lookup['assays_scanned']), (6533, 218))
        self.assertTrue(all(not v for v in lookup['linked_tables'].values()))
        rows = a.read(self.out / 'related_records.json')
        self.assertEqual(len(rows), 8)
        self.assertFalse(any(r['assigned_to_candidate'] for r in rows))
        self.assertEqual(next(r for r in rows if r['record_id'] == 'AP00004')['sequence_coverage_status'], 'region_length_mismatch')

    def test_reproducibility_and_no_test_metrics_access(self):
        original_read = a.read
        def guarded(path):
            if '/007/' in str(path):raise AssertionError('No parsing outer-test results')
            return original_read(path)
        with patch.object(a, 'read', side_effect=guarded):
            new = Path(self.tmp.name) / 'repeat'
            a.build(PROJECT, new)
        self.assertEqual({f.name: a.sha(f) for f in self.out.iterdir()}, {f.name: a.sha(f) for f in new.iterdir()})
        sealed = a.PACKAGE / 'results'
        if sealed.exists():
            self.assertEqual({f.name: a.sha(f) for f in self.out.iterdir()}, {f.name: a.sha(f) for f in sealed.iterdir()})
        self.assertFalse(any(k in a.__dict__ for k in ['sklearn', 'torch', 'tensorflow']))

    def test_labels_and_service_fields_do_not_enter_sequence_logic(self):
        s = {'seq_raw': 'A' * 20, 'seq_effective': 'A' * 20}
        x = dict(s, label='positive', group_id='old', PMID='123', endpoint='tem')
        y = dict(s, label='conditional_negative', group_id='new', PMID='456', endpoint='other')
        self.assertEqual(a.sequence_decision(x, y, self.rule, self.ac, all_optima), a.sequence_decision(s, s, self.rule, self.ac, all_optima))

    def test_protected_output_and_no_overwrite(self):
        with self.assertRaises(ValueError): a.build(PROJECT, PROJECT / 'data/reviews/008/results')
        with self.assertRaises(ValueError): a.build(PROJECT, self.out)


if __name__ == '__main__':
    unittest.main(verbosity=2)
