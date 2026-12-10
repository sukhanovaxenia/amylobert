"""Population-wide self-checks, negative controls and deterministic rebuild tests."""
import argparse
import copy
import itertools
import json
import tempfile
import unittest
from collections import Counter, defaultdict
from pathlib import Path
from common_005 import (CODE_ROOT, load_selected, read_json, read_tsv, sha,
                        verify_inputs, verify_package, validate_output)
import build_features_005 as bf
import homology_005 as hg
import report_005 as report

PROJECT = CODE_ROOT
RESULTS = CODE_ROOT / 'data/reviews/005/results'


class Stage005(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.selected = load_selected(PROJECT)
        cls.curation = read_json(CODE_ROOT / 'data/reviews/005/input/curation.json')
        cls.config = read_json(CODE_ROOT / 'configs/stage005/homology.json')
        cls.families = read_json(CODE_ROOT / 'data/reviews/005/input/families.json')
        cls.f = {r['case_id']: r for r in read_json(RESULTS / 'features.json')}
        cls.m = {r['case_id']: r for r in read_json(RESULTS / 'metadata.json')}
        cls.labels = {r['case_id']: r['model_label'] for r in read_json(RESULTS / 'labels.json')}
        cls.pairs = read_json(RESULTS / 'pairwise.json')
        cls.members = read_json(RESULTS / 'group_membership.json')
        cls.summaries = read_json(RESULTS / 'connectivity_summary.json')

    def test_01_frozen_input_integrity(self):
        counts = verify_inputs(PROJECT)
        self.assertGreater(counts['003'], 20)
        self.assertGreater(counts['004'], 20)

    def test_02_checksum_negative_control(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp); (p / 'data.txt').write_text('original')
            (p / 'SHA256SUMS').write_text(sha(p / 'data.txt') + '  data.txt\n')
            self.assertEqual(verify_package(p), 1)
            (p / 'data.txt').write_text('changed')
            with self.assertRaises(ValueError):
                verify_package(p)

    def test_03_population_labels_links(self):
        self.assertEqual(len(self.selected), 30)
        self.assertEqual(len({r['arm']['observation_id'] for r in self.selected}), 29)
        self.assertEqual(Counter(self.labels.values()), {1: 25, 0: 5})
        self.assertEqual(set(self.f), set(self.m))
        self.assertEqual(set(self.f), set(self.labels))
        for r in self.selected:
            cid = r['arm']['case_id']
            self.assertEqual(self.m[cid]['observation_id'], r['arm']['observation_id'])
            self.assertEqual(self.m[cid]['arm_code'], r['arm']['arm_code'])

    def test_04_all_numeric_missing_values_preserved(self):
        for r in self.selected:
            a = r['arm']; f = self.f[a['case_id']]
            for old, new in [('ph', 'ph'), ('temperature_c', 'temperature_c'),
                             ('concentration', 'concentration_value')]:
                with self.subTest(case=a['case_id'], field=new):
                    expected = None if a[old] == '' else float(a[old])
                    self.assertEqual(f[new], expected)
            self.assertEqual(f['ph_is_missing'], a['ph'] == '')
            self.assertEqual(f['temperature_c_is_missing'], a['temperature_c'] == '')
            self.assertEqual(f['concentration_is_missing'], a['concentration'] == '')
            self.assertIsNone(f['ionic_strength_mm'])
        self.assertEqual(sum(f['ph'] is None for f in self.f.values()), 6)
        self.assertEqual(sum(f['temperature_c'] is None for f in self.f.values()), 12)
        self.assertEqual(sum(f['concentration_value'] is None for f in self.f.values()), 5)

    def test_05_concentration_dimensions_and_unknown_units(self):
        for r in self.selected:
            f = self.f[r['arm']['case_id']]; unit = r['arm']['concentration_unit']
            if unit in ('µM', 'mM'):
                self.assertIsNone(f['concentration_mass_mg_ml'])
                self.assertEqual(f['concentration_dimension'], 'molar')
                self.assertEqual(f['concentration_molar_um'], float(r['arm']['concentration']) *
                                 (1000 if unit == 'mM' else 1))
            elif unit in ('µg/mL', 'mg/mL'):
                self.assertIsNone(f['concentration_molar_um'])
                self.assertEqual(f['concentration_dimension'], 'mass_per_volume')
            else:
                self.assertIsNone(f['concentration_molar_um'])
                self.assertIsNone(f['concentration_mass_mg_ml'])
        self.assertEqual(bf.concentration(50, 'µg/mL')['concentration_mass_mg_ml'], .05)
        with self.assertRaises(ValueError):
            bf.concentration(5, '')
        self.assertIsNone(bf.concentration(None, '')['concentration_value'])

    def test_06_windows_no_midpoints_or_approximate_point_features(self):
        for r in self.selected:
            a = r['arm']; f = self.f[a['case_id']]
            if a['window_kind'] == 'exact':
                self.assertEqual(f['obs_time_exact_h'], float(a['window_min_h']))
            elif a['window_kind'] == 'reported_range':
                self.assertIsNone(f['obs_time_exact_h'])
                self.assertEqual(f['obs_time_min_h'], float(a['window_min_h']))
                self.assertEqual(f['obs_time_max_h'], float(a['window_max_h']))
            else:
                self.assertEqual(a['window_kind'], 'approximate')
                self.assertIsNone(f['obs_time_min_h'])
                self.assertIsNone(f['obs_time_max_h'])
                self.assertIsNone(f['obs_time_exact_h'])
                self.assertNotIn('obs_time_approx_h', f)
        self.assertIsNone(bf.window('qualitative', None, None)['obs_time_exact_h'])
        with self.assertRaises(ValueError):
            bf.window('exact', None, None)

    def test_07_sequences_and_tag_not_double_applied(self):
        for r in self.selected:
            m = r['material']; f = self.f[r['arm']['case_id']]
            self.assertEqual(f['seq_raw'], m['source_sequence'])
            self.assertEqual(f['seq_effective'], m['assayed_sequence'])
            self.assertEqual(f['seq_effective'], m['sequence_prefix'] + f['seq_raw'])
        ure = [f for cid, f in self.f.items() if self.m[cid]['observation_id'] == 'Ure2-1-354']
        self.assertEqual(len(ure), 2)
        for f in ure:
            self.assertEqual(len(f['seq_raw']), 354)
            self.assertEqual(len(f['seq_effective']), 367)
            self.assertEqual(f['tag_sequence'], 'MHHHHHHMYPRGN')
            self.assertTrue(f['chem_ile_13C_15N'])

    def test_08_ure2_branches_remain_distinct(self):
        arms = {self.m[cid]['arm_code']: f for cid, f in self.f.items()
                if self.m[cid]['observation_id'] == 'Ure2-1-354'}
        self.assertEqual(arms['SP']['obs_time_exact_h'], 72)
        self.assertEqual(arms['EX']['obs_time_exact_h'], 96)
        self.assertEqual(arms['SP']['concentration_mass_mg_ml'], 2)
        self.assertEqual(arms['EX']['concentration_mass_mg_ml'], .2)
        self.assertEqual(arms['SP']['seeding_category'], 'unseeded')
        self.assertEqual(arms['EX']['seeding_category'], 'prion_extract_seed')
        self.assertEqual(arms['EX']['sonication_time_h'], 48)
        self.assertIsNone(arms['SP']['temperature_c'])

    def test_09_chemistry_positive_unknown_controls(self):
        by_oid = {self.m[cid]['observation_id']: f for cid, f in self.f.items()}
        capped = by_oid['AmyPro-AP00025-region']
        self.assertEqual((capped['n_terminus'], capped['c_terminus']), ('acetylated', 'capped'))
        self.assertTrue(capped['chem_c_amidation'])
        self.assertEqual(capped['agitation_duration_h'], 48)
        self.assertEqual(capped['obs_time_exact_h'], 96)
        self.assertTrue(by_oid['8A7T-D76N-2PFa']['chem_disulfide_C25_C80'])
        self.assertTrue(by_oid['8TTL-AT8-3E']['chem_phosphomimetic_substitutions'])
        self.assertFalse(by_oid['8TTL-AT8-3E']['anionic_cofactor_present'])
        self.assertIsNone(by_oid['OVA-364-369']['chem_disulfide_C25_C80'])
        self.assertEqual(by_oid['029:hnRNPA1-nonRAC']['n_terminus'], 'free')
        self.assertEqual(by_oid['hCT-control-FNKF']['c_terminus'], 'free')
        self.assertFalse(by_oid['SNCA-41-140-minor-S12']['tag_retained'])

    def test_10_no_branch_or_stock_transfer(self):
        by_oid = {self.m[cid]['observation_id']: f for cid, f in self.f.items()}
        self.assertIsNone(by_oid['027:SMA-mica-acid']['nacl_mm'])
        self.assertEqual(by_oid['027:SMA-mica-neutral']['nacl_mm'], 100)
        self.assertEqual(by_oid['AmyPro-AP00017-4-region']['nacl_mm'], 2000)
        self.assertIsNone(by_oid['hCT-control-DFN']['concentration_value'])
        self.assertEqual(by_oid['hCT-control-DFN']['stock_solvent'], 'DMSO')
        self.assertEqual(by_oid['OVA-364-369']['stock_solvent'], 'HFIP')
        self.assertIsNone(by_oid['OVA-364-369']['final_stock_solvent_fraction'])
        self.assertEqual(by_oid['AmyPro-AP00090-1-region']['concentration_molar_um'], 500)

    def test_11_no_service_or_outcome_features(self):
        schema = read_json(RESULTS / 'feature_schema.json')
        forbidden = {'label', 'model_label', 'source_label', 'pmid', 'source', 'source_key',
                     'homology_group_id', 'scenario', 'legacy_fold', 'strict_block',
                     'observation_id', 'endpoint_type', 'outcome', 'admission_status', 'decision'}
        for f in self.f.values():
            self.assertFalse(set(f) & forbidden)
            self.assertEqual(set(f) - {'case_id'}, set(schema['feature_columns']))
        altered = copy.deepcopy(self.selected)
        for r in altered:
            r['arm']['model_label'] = '0' if r['arm']['model_label'] == '1' else '1'
            r['admission']['source_observation_evidence'] = 'OUTCOME_SENTINEL'
            r['grouping']['reviewed_pmid'] = 'PMID_SENTINEL'
            r['grouping']['legacy_fold'] = 'FOLD_SENTINEL'
        features, _, _ = bf.encode(altered, self.curation)
        self.assertEqual({r['case_id']: r for r in features}, self.f)

    def test_12_pairwise_complete_and_metrics_consistent(self):
        keys = {(r['case_a'], r['case_b'], r['sequence_view'], r['mode']) for r in self.pairs}
        expected = {(a, b, v, m) for a, b in itertools.combinations(sorted(self.f), 2)
                    for v in ['raw', 'effective'] for m in ['global', 'local']}
        self.assertEqual(len(self.pairs), 1740)
        self.assertEqual(keys, expected)
        for r in self.pairs:
            width = r['alignment_columns']
            self.assertLessEqual(r['identity'], r['similarity'])
            self.assertTrue(0 <= r['similarity'] <= 1)
            self.assertEqual(len(r['aligned_a']), len(r['aligned_b']))
            if width:
                self.assertEqual(r['matches'], sum(a == b and a != '-' for a, b in
                                                  zip(r['aligned_a'], r['aligned_b'])))
                self.assertEqual(r['identity'], r['matches'] / width)
            if r['mode'] == 'global':
                for side in ['a', 'b']:
                    self.assertEqual(r['aligned_' + side].replace('-', ''),
                                     self.f[r['case_' + side]]['seq_' + r['sequence_view']])

    def test_13_alignment_known_controls_and_orientation(self):
        r = hg.pair_metrics('ACDE', 'ACDF', 'global', self.config)
        self.assertEqual(r['identity'], .75)
        self.assertEqual(r['score'], 16)
        same = hg.pair_metrics('ACDE', 'ACDE', 'global', self.config)
        self.assertEqual(same['identity'], 1)
        none = hg.pair_metrics('W', 'D', 'local', self.config)
        self.assertEqual(none['alignment_columns'], 0)
        a = hg.pair_metrics('AAAACD', 'ACD', 'local', self.config)
        b = hg.pair_metrics('ACD', 'AAAACD', 'local', self.config)
        self.assertEqual(a['identity'], b['identity'])
        self.assertEqual(a['coverage_a'], b['coverage_b'])
        self.assertEqual(a['coverage_b'], 1)
        self.assertEqual(a['coverage_a'], .5)

    def test_14_transitivity_and_order_invariance(self):
        one = hg.components(['a', 'b', 'c', 'd'], [('a', 'b'), ('b', 'c')])
        two = hg.components(['d', 'c', 'b', 'a'], [('c', 'b'), ('b', 'a')])
        self.assertEqual(one, two)
        self.assertEqual(one['a'], one['c'])
        self.assertNotEqual(one['a'], one['d'])

    def test_15_group_population_balance_and_mandatory_links(self):
        mandatory = hg.mandatory_links(self.m, self.f, self.families)
        scenarios = defaultdict(dict)
        for r in self.members:
            self.assertNotIn(r['case_id'], scenarios[r['scenario']])
            scenarios[r['scenario']][r['case_id']] = r['homology_group_id']
        self.assertEqual(len(scenarios), 60)
        for groups in scenarios.values():
            self.assertEqual(set(groups), set(self.f))
            for link in mandatory:
                self.assertEqual(groups[link['case_a']], groups[link['case_b']])
        for r in self.summaries:
            self.assertEqual((r['positive'], r['conditional_negative']), (25, 5))
            self.assertLessEqual(r['negative_components'], 3)

    def test_16_threshold_monotonicity(self):
        for policy, metric, view in itertools.product(self.config['family_policies'], self.config['metrics'],
                                                       self.config['sequence_views']):
            rows = sorted([r for r in self.summaries if r['metric'] == metric
                           and r['sequence_view'] == view and r['family_policy'] == policy],
                          key=lambda r: r['threshold'])
            self.assertEqual([r['components'] for r in rows], sorted(r['components'] for r in rows))

    def test_17_fold_guard_positive_and_negative_controls(self):
        groups = hg.components(['a', 'b', 'c'], [('a', 'b')])
        hg.assert_no_fold_leakage(groups, {'a': 1, 'b': 1, 'c': 2})
        with self.assertRaises(ValueError):
            hg.assert_no_fold_leakage(groups, {'a': 1, 'b': 2, 'c': 2})
        with self.assertRaises(ValueError):
            hg.assert_no_fold_leakage(groups, {'a': 1})
        with self.assertRaises(ValueError):
            hg.assert_no_fold_leakage(groups, {'a': 1, 'b': 1, 'c': None})

    def test_18_real_group_guard_and_legacy_diagnostic(self):
        legacy = {cid: m['legacy_fold'] for cid, m in self.m.items()}
        for s in self.summaries:
            groups = {r['case_id']: r['homology_group_id'] for r in self.members
                      if r['scenario'] == s['scenario']}
            # A group-ID-as-partition fixture tests the guard; it is not a proposed fold assignment.
            hg.assert_no_fold_leakage(groups, groups)
            violations = hg.fold_violations(groups, legacy)
            self.assertEqual(len(violations), s['legacy_fold_leaking_components'])
        self.assertTrue(any(r['legacy_fold_leaking_components'] > 0 for r in self.summaries))
        self.assertTrue(any(r['legacy_fold_leaking_components'] == 0 for r in self.summaries))
        self.assertIsNone(read_json(RESULTS / 'homology_summary.json')['final_folds'])

    def test_19_groups_do_not_depend_on_labels(self):
        flipped = {c: 1 - y for c, y in self.labels.items()}
        scan = hg.graph_scan(self.f, self.m, flipped, self.pairs, self.config, self.families)
        self.assertEqual(scan[1], self.members)

    def test_20_reproducibility_and_json_tsv_population(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / 'results'
            bf.build(PROJECT, out); hg.build(PROJECT, out)
            report.build(out)
            for file in sorted(out.iterdir()):
                self.assertEqual(file.read_bytes(), (RESULTS / file.name).read_bytes(), file.name)
            self.assertEqual((out.parent / 'README.md').read_bytes(),
                             (RESULTS.parent / 'README.md').read_bytes())
        for name in ['features', 'metadata', 'labels']:
            rows = read_tsv(RESULTS / (name + '.tsv'))
            self.assertEqual(len(rows), 30)
            self.assertEqual({r['case_id'] for r in rows}, set(self.f))

    def test_21_stale_features_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp); bf.build(PROJECT, out)
            rows = read_json(out / 'features.json'); rows[0]['ph'] = 999
            (out / 'features.json').write_text(json.dumps(rows))
            with self.assertRaises(ValueError):
                hg.build(PROJECT, out)

    def test_22_readiness_not_promoted(self):
        for file in ['feature_summary.json', 'homology_summary.json']:
            self.assertFalse(read_json(RESULTS / file)['training_ready'])
        self.assertFalse(self.config['folds_assigned'])
        for path in [PROJECT / 'data/reviews/003', PROJECT / 'data/reviews/004/results',
                     PROJECT.parent / 'amylodb/data/releases/amylodb-2026.12.03.graph1']:
            with self.assertRaises(ValueError):
                validate_output(PROJECT, path)

    def test_23_family_annotations_complete_and_shared_ids_audited(self):
        references = CODE_ROOT / 'data/reviews/005/input/family_sources'
        self.assertEqual(len(self.families), 15)
        shared = defaultdict(set)
        for parent, family in self.families.items():
            source = read_json(references / (family['uniprot_accession'] + '.json'))
            self.assertEqual(source['primaryAccession'], family['uniprot_accession'])
            for database, field in [('InterPro', 'interpro_ids'), ('Pfam', 'pfam_ids')]:
                ids = {x['id'] for x in source['uniProtKBCrossReferences'] if x['database'] == database}
                self.assertEqual(ids, set(family[field]))
                for identifier in ids:
                    shared[identifier].add(parent)
        shared = {k: v for k, v in shared.items() if len(v) > 1}
        self.assertEqual(set(shared), {'IPR007110', 'IPR036179', 'IPR013783'})
        for members in shared.values():
            self.assertEqual(members, {'germline:human:IGKV4-1', 'uniprot:P61769'})
        for r in self.summaries:
            if r['family_policy'] == 'shared_ig_superfamily':
                groups = {v['case_id']: v['homology_group_id'] for v in self.members
                          if v['scenario'] == r['scenario']}
                cases = [cid for cid, m in self.m.items() if set(m['parent_keys']) &
                         {'germline:human:IGKV4-1', 'uniprot:P61769'}]
                self.assertEqual(len({groups[c] for c in cases}), 1)

    def test_24_recipe_amounts_have_same_arm_evidence(self):
        import re
        aliases = {'tris_hcl': 'Tris-HCl', 'protease_inhibitors': 'protease inhibitors'}
        for r in self.selected:
            a = r['arm']; medium = a['medium_or_material']
            for component in self.curation[a['case_id']]['components']:
                name = aliases.get(component['name'], component['name'])
                self.assertIn(name.lower(), medium.lower())
                if component['value'] is not None:
                    hits = re.findall(r'([0-9.]+)\s*' + re.escape(component['unit']) +
                                      r'\s+(?:sodium\s+)?' + re.escape(name), medium, re.I)
                    self.assertIn(float(component['value']), [float(v) for v in hits],
                                  (a['case_id'], component))

    def test_25_raw_effective_union_membership_comparison(self):
        # This is an observed property of this cohort, not a general assumption about tags.
        membership = defaultdict(dict)
        for r in self.members:
            membership[r['scenario']][r['case_id']] = r['homology_group_id']
        for policy, metric, threshold in itertools.product(self.config['family_policies'],
                                                           self.config['metrics'], self.config['thresholds']):
            scenarios = [membership[f'{policy}_{metric}_{view}_{threshold:.2f}']
                         for view in ['raw', 'effective', 'union']]
            self.assertEqual(scenarios[0], scenarios[1])
            self.assertEqual(scenarios[1], scenarios[2])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project', type=Path, default=CODE_ROOT)
    parser.add_argument('--results', type=Path, default=RESULTS)
    args = parser.parse_args()
    PROJECT, RESULTS = args.project, args.results
    unittest.main(argv=['test_005.py'], verbosity=2)
