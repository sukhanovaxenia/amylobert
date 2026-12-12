"""No-fit self-checks with counterexamples to provenance and endpoint promotion."""
import ast
import collections
import copy
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
from common_cycle2 import ROOT,PACKAGE,read,sha,verify,tsv
from review_cycle2 import build,templates,eligible,key,GATES,clean_template
from graph_cycle2 import components,seq_audit
BASE=read(PACKAGE/'input/baseline.json')
PROJECT=ROOT if (ROOT/'data/reviews/012').exists() else Path(BASE['project_root'])
RESULT=PACKAGE/'results'
POLICY=read(ROOT/'configs/stage012_cycle2/review_policy.json')

class Cycle2(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows=read(RESULT/'record_passports.json');cls.byid={r['record_id']:r for r in cls.rows}
    def test_01_frozen_files(self):
        self.assertEqual(verify(PROJECT),dict(frozen_review_files=395,old_code_files=43,release_files=21))
    def test_02_all_templates_and_population(self):
        r,old,b,paired,branches=templates(PROJECT)
        self.assertEqual((len(r),len(old),len(b),len(paired),len(branches)),(303,270,22,66,27))
        self.assertEqual(len({r['sequence'] for r in self.rows}),237)
        self.assertEqual(collections.Counter(r['source_identifier'] for r in self.rows),POLICY['expected_batch_counts'])
        self.assertEqual(len(read(RESULT/'combined_queue_index.json')),573)
        self.assertEqual(collections.Counter(r['length_stratum'] for r in self.rows),{'short_lt15':268,'length15_49':35})
    def test_03_wrong_source_even_with_matching_sequence_rejected(self):
        def corrupt(path):
            rows=tsv(path)
            if path.name=='cycle2_012_record_passports_template_303rows.tsv':rows[0]['source_identifier']='pmid:20154676'
            return rows
        with patch('review_cycle2.tsv',side_effect=corrupt),self.assertRaises(AssertionError):templates(PROJECT)
        prior={key(r):r for r in read(PROJECT/'data/reviews/011/results/provenance_records.json')}
        for r in self.rows:
            self.assertEqual([r['source_identifier']],prior[key(r)]['source_identifiers'])
            self.assertFalse(r['provenance_transferred_from_graph_or_sequence'])
            self.assertFalse(r['label_changed'])
    def test_04_typed_booleans_and_gates(self):
        self.assertIs(clean_template({'flag':'False'})['flag'],False)
        good=dict.fromkeys(GATES,True)
        self.assertTrue(eligible(good))
        for k in GATES:
            for v in [False,None,'True',1]:self.assertFalse(eligible({**good,k:v}))
        self.assertFalse(eligible({**good,'source_label_conflict':True}))
        self.assertTrue(all(not eligible(r) and r['decision']=='DEFER' for r in self.rows))
    def test_05_no_cross_row_imputation(self):
        annotations={key(a):a['fields'] for a in read(PACKAGE/'input/row_annotations.json')}
        fields=['seq_effective','concentration_value','concentration_unit','pH','temperature','buffer_salts','agitation','seeding','n_terminus','c_terminus','observation_window']
        for r in self.rows:
            a=annotations.get(key(r),{})
            for f in fields:self.assertEqual(r.get(f),a.get(f),(r['record_id'],f))
            self.assertFalse(r['arm_window_verified'])
            self.assertTrue(r['conditions_without_imputation'])
    def test_06_effective_requires_explicit_chemistry(self):
        known=[r for r in self.rows if r['seq_effective'] is not None]
        self.assertEqual({r['record_id'] for r in known},{'CPAD_1882','CPAD_1899','CPAD_1924','CPAD_1938'})
        self.assertTrue(all(r['assayed_material_verified'] and r['n_terminus']==r['c_terminus']=='free' and r['seq_effective']==r['sequence'] for r in known))
        self.assertIsNone(self.byid['CPAD_1973']['seq_effective'])
    def test_07_direct_negative_not_sufficient(self):
        direct=[r for r in self.rows if r['negative_direct_endpoint_verified']]
        self.assertEqual(len(direct),7)
        self.assertEqual({r['sequence'] for r in direct},{'FERQHM','IHKAQN','ISMTTS','GLWVIYSTDEAKGAIVLSK'})
        self.assertTrue(all(not r['pilot_admissible'] and not r['arm_window_verified'] for r in direct))
        self.assertFalse(self.byid['CPAD_949']['negative_direct_endpoint_verified'])
    def test_08_readout_window_not_negative_morphology(self):
        gal=[r for r in self.rows if r['source_identifier']=='pmid:25172508']
        self.assertEqual(len(gal),5)
        for r in gal:
            self.assertTrue(r['measured_readout_window_verified'])
            self.assertIn('ThT',r['observation_window_scope'])
            self.assertFalse(r['negative_direct_endpoint_verified'])
            self.assertFalse(r['arm_window_verified'])
    def test_09_molar_and_mass_units_and_afm_window(self):
        r=self.byid['CPAD_1861']
        self.assertEqual((r['concentration_value'],r['concentration_unit']),(500,'µM'))
        self.assertEqual((r['stock_concentration_value'],r['stock_concentration_unit']),(5,'mg/mL'))
        self.assertIsNone(r['solvent_final_fraction'])
        self.assertIn('which termination',r['observation_window_scope'])
        self.assertFalse(r['arm_window_verified'])
    def test_10_label_conflicts_preserved(self):
        for rid in ['CPAD_1747','CPAD_1752']:
            r=self.byid[rid]
            self.assertTrue(r['source_label_conflict'])
            self.assertFalse(r['source_row_and_label_verified'])
            self.assertFalse(r['negative_direct_endpoint_verified'])
            self.assertIsNone(r['observation_window'])
            self.assertIn('36 h',r['published_positive_endpoint_context'])
    def test_11_access_not_absence(self):
        sources=read(RESULT/'source_reviews.json')
        self.assertEqual(sum(r['full_text_read'] for r in sources),4)
        for r in self.rows:
            if not r['full_text_read']:self.assertIn('full_text_and_original_table_not_retrieved',r['blocking_reasons'])
        self.assertTrue(all(r['status'] in ['available','not_retrieved'] for r in read(RESULT/'source_access_log.json')))
    def test_12_graph_population_and_immutable_subgraph(self):
        nodes=read(RESULT/'joint_nodes.json')
        self.assertEqual(len(nodes),645)
        self.assertEqual(sum(r['role']=='development' for r in nodes),30)
        self.assertEqual(sum(r['role']=='deferred004' for r in nodes),34)
        old={r['node_id']:r for r in read(PROJECT/'data/reviews/012/results/joint_nodes.json')}
        self.assertTrue(all(r==old[r['node_id']] for r in nodes if r['node_id'] in old))
        pairs=read(RESULT/'joint_pair_audit.json')
        self.assertEqual(len(pairs),645*644//2)
        oldpairs=read(PROJECT/'data/reviews/012/results/joint_pair_audit.json')
        self.assertEqual([p for p in pairs if p['a'] in old and p['b'] in old],oldpairs)
    def test_13_transitivity_both_contours_and_unknowns(self):
        self.assertEqual(components(['old','bridge','new','isolated'],[('old','bridge'),('bridge','new')]),[['bridge','new','old'],['isolated']])
        overlap=read(RESULT/'joint_overlap_audit.json')
        self.assertEqual(collections.Counter(r['contour'] for r in overlap),{'group_primary':573,'group_conservative_ig':573})
        self.assertTrue(all(not r['no_overlap_certified'] for r in overlap))
        groups=read(PROJECT/'data/reviews/006/results/group_mapping.json')
        self.assertEqual((len({r['group_primary'] for r in groups}),len({r['group_conservative_ig'] for r in groups})),(15,14))
    def test_19_paths_are_supported_not_provenance(self):
        pairs = read(RESULT/'joint_pair_audit.json')
        known = {tuple(sorted((p['a'],p['b']))) for p in pairs if p['known_context_edge']}
        groups = {r['case_id']:r for r in read(PROJECT/'data/reviews/006/results/group_mapping.json')}
        paths = read(RESULT/'context_path_witnesses.json')
        self.assertEqual(len(paths),1146)
        for row in paths:
            path = row['context_path_to_development']
            if path:
                self.assertEqual(path[0],row['node_id']);self.assertIn(path[-1],groups)
                for a,b in zip(path,path[1:]):
                    self.assertTrue(tuple(sorted((a,b))) in known or (a in groups and b in groups and groups[a][row['contour']]==groups[b][row['contour']]))
            self.assertFalse(row['provenance_transferred'])
    def test_14_short_sequences_and_all_optima(self):
        def fail(*args):self.fail('Short chain aligned')
        self.assertFalse(seq_audit({'seq_raw':'STVIIE'},{'seq_raw':'STVIDE'},POLICY['sequence_rule'],{},fail)['diagnostic_sequence_edge'])
        a={'seq_raw':'A'*15,'seq_effective':'A'*15};b={'seq_raw':'V'*15,'seq_effective':'V'*15}
        def mixed(*args):return [dict(identity=.6,coverage_a=.9,coverage_b=.9),dict(identity=.4,coverage_a=.9,coverage_b=.9)]
        d=seq_audit(a,b,POLICY['sequence_rule'],{},mixed)
        self.assertTrue(d['ambiguous_alt_optimum_pair']);self.assertFalse(d['diagnostic_sequence_edge'])
        def good(*args):return [dict(identity=.5,coverage_a=.8,coverage_b=.8)]
        self.assertTrue(seq_audit(a,b,POLICY['sequence_rule'],{},good)['diagnostic_sequence_edge'])
    def test_15_no_fit_or_admission(self):
        for f in (ROOT/'scripts/stage012_cycle2').glob('*.py'):
            for n in ast.walk(ast.parse(f.read_text())):
                if isinstance(n,ast.Call) and isinstance(n.func,ast.Attribute):self.assertNotIn(n.func.attr,['fit','fit_transform','partial_fit','predict','predict_proba'])
                if isinstance(n,(ast.Import,ast.ImportFrom)):
                    module=n.module if isinstance(n,ast.ImportFrom) else ','.join(a.name for a in n.names)
                    self.assertFalse(any(x in module for x in ['sklearn','torch','tensorflow','stage007']))
        s=read(RESULT/'summary.json');self.assertFalse(s['training_ready']);self.assertFalse(s['model_fit_performed']);self.assertEqual(s['admissions'],0)
        labels=tsv(PROJECT/'data/reviews/005/results/labels.tsv')
        self.assertEqual(collections.Counter(r['label'] for r in labels),{'positive':25,'conditional_negative':5})
    def test_16_byte_reproducibility(self):
        with tempfile.TemporaryDirectory() as t:
            out=Path(t)/'rerun';build(PROJECT,out)
            self.assertEqual({p.name:sha(p) for p in out.iterdir()},{p.name:sha(p) for p in RESULT.iterdir()})
    def test_17_no_overwrite(self):
        with self.assertRaises(ValueError):build(PROJECT,RESULT)
    def test_18_buckets_not_verified_arms(self):
        rows=read(RESULT/'branch_journal.json')
        self.assertEqual(sum(r['records'] for r in rows),303)
        self.assertTrue(all(not r['verified_experimental_arm'] and len(r['required_review'])==6 for r in rows))

if __name__=='__main__':unittest.main(verbosity=2)
