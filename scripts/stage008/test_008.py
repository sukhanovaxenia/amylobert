"""No-fit integration and independent arithmetic controls for stage008."""
import ast
import copy
import itertools
import math
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
from common_008 import ROOT, PACKAGE, inputs, read, sha, verify, digest, specification, protect
from descriptors_008 import AA, INPUTS, composition, build_descriptor, numeric_projection, population
from audit_008 import build, old_projection, missingness, PARAMS
from expansion_008 import admission_gate, components, compare_conditions
from report_008 import build as report

PROJECT=ROOT
if '--project' in sys.argv:
    i=sys.argv.index('--project');PROJECT=Path(sys.argv[i+1]);del sys.argv[i:i+2]
OUT=PACKAGE/'results'


class Stage008(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data=inputs(PROJECT);cls.desc=population(cls.data['features'])

    def test_01_frozen_inputs_and_population(self):
        checked=verify(PROJECT)
        self.assertEqual(checked['frozen_review_files'],195)
        self.assertEqual(checked['release_files'],21)
        self.assertEqual(len(self.data['features']),30)
        self.assertEqual(sum(r['model_label'] for r in self.data['labels'].values()),25)
        ure=[m for m in self.data['metadata'].values() if m['observation_id']=='Ure2-1-354']
        self.assertEqual({m['arm_code'] for m in ure},{'SP','EX'})

    def test_02_manual_short_peptide_counts(self):
        expected={'DFNKF':{'D':1,'F':2,'N':1,'K':1},'DANKA':{'D':1,'A':2,'N':1,'K':1},
                  'DFNK':{'D':1,'F':1,'N':1,'K':1},'FNKF':{'F':2,'N':1,'K':1},
                  'GGGYGGS':{'G':5,'Y':1,'S':1}}
        for seq,counts in expected.items():
            c=composition(seq)
            self.assertEqual({a:c['count_'+a] for a in AA if c['count_'+a]},counts)
            for a in AA:self.assertEqual(c['fraction_'+a],counts.get(a,0)/len(seq))
        for cid,f in self.data['features'].items():
            for view in ['raw','effective']:
                c=self.desc[cid][view];seq=f['seq_'+view]
                self.assertEqual(sum(c['count_'+a] for a in AA),len(seq))
                for a in AA:self.assertEqual(c['count_'+a],seq.count(a))
                self.assertAlmostEqual(sum(c['fraction_'+a] for a in AA),1.)

    def test_03_missing_ambiguous_and_invalid_tokens(self):
        for seq in [None,'']:
            c=composition(seq);self.assertIsNone(c['length'])
            self.assertTrue(all(c['count_'+a] is None for a in AA))
        c=composition('ABZJXUO')
        self.assertEqual(c['count_A'],1);self.assertEqual(c['unresolved_count'],6)
        self.assertEqual(c['fraction_A'],1/7)
        for seq in ['Ac-DFNK','[13C]I','gG','A-A','A A','A*']:
            with self.assertRaises(ValueError):composition(seq)
        f={k:self.data['features'][next(iter(self.data['features']))][k] for k in INPUTS}
        f['seq_effective']=None
        self.assertEqual(build_descriptor(f)['effective']['status'],'missing')

    def test_04_tag_isotope_caps_and_variant(self):
        for cid,m in self.data['metadata'].items():
            d=self.desc[cid]
            if m['observation_id']=='Ure2-1-354':
                self.assertEqual((d['raw']['length'],d['effective']['length'],d['tag_only']['length']),(354,367,13))
                self.assertEqual(d['tag_decomposition_status'],'verified_N_terminal_tag_plus_raw')
                for a in AA:self.assertEqual(d['effective']['count_'+a],d['raw']['count_'+a]+d['tag_only']['count_'+a])
                self.assertTrue(d['chemistry']['chem_ile_13C_15N'])
                self.assertEqual(d['raw']['count_I'],d['effective']['count_I'])
            if m['observation_id']=='AmyPro-AP00025-region':
                self.assertEqual(d['effective']['length'],10)
                self.assertTrue(d['chemistry']['chem_n_acetylation']);self.assertTrue(d['chemistry']['chem_c_amidation'])
            if m['observation_id']=='8TTL-AT8-3E':
                seq=self.data['features'][cid]['seq_effective']
                self.assertEqual(''.join(seq[i-1] for i in [144,147,150]),'EEE')
                self.assertTrue(d['chemistry']['chem_phosphomimetic_substitutions'])
            if m['observation_id']=='029:hnRNPA1-nonRAC':
                self.assertEqual(d['chemistry']['n_terminus'],'free')
                self.assertIsNone(d['chemistry']['chem_n_acetylation'])
        f={k:self.data['features']['C-2b04ee623d06f8ea'][k] for k in INPUTS}
        f['seq_effective']='GGG'
        self.assertEqual(build_descriptor(f)['tag_decomposition_status'],'retained_tag_decomposition_unresolved')

    def test_05_order_and_chemistry_controls(self):
        self.assertEqual(composition('DFNK'),composition('KNFD'))
        for cid,f in self.data['features'].items():
            row={k:f[k] for k in INPUTS};before=build_descriptor(row)
            row['chem_ile_13C_15N']=True
            after=build_descriptor(row)
            self.assertEqual(numeric_projection(before),numeric_projection(after))
        self.assertEqual(self.desc,population(dict(reversed(list(self.data['features'].items())))))

    def test_06_forbidden_fields_and_metadata_interventions(self):
        row={k:next(iter(self.data['features'].values()))[k] for k in INPUTS}
        for key in ['case_id','label','labels','model_label','group_id','group_primary','group_conservative_ig',
                    'PMID','pmid','source','endpoint','outcome','legacy_fold','outer_test','predictions']:
            with self.assertRaises(ValueError):build_descriptor({**row,key:'INJECTED'})
        altered=copy.deepcopy(self.data)
        for x in altered['labels'].values():x['model_label']=1-x['model_label']
        for x in altered['metadata'].values():x.update(pmid='NEW',source='NEW',endpoint_type='NEW')
        for x in altered['groups'].values():x.update(group_primary='NEW',group_conservative_ig='NEW')
        self.assertEqual(population(altered['features']),self.desc)
        for row in read(OUT/'sequence_descriptors_candidate.json'):
            self.assertEqual(len(row),129)
            self.assertTrue(all(k.startswith(('raw_','effective_','tag_only_')) for k in row))

    def test_07_collisions_and_conditions_are_not_erased(self):
        old=read(OUT/'collisions_007_reproduced.json')
        self.assertEqual(old,read(PROJECT/'data/reviews/007/results/feature_signature_collisions.json'))
        self.assertEqual(len(old),2)
        self.assertFalse(read(OUT/'collisions_augmented_diagnostic.json'))
        comp=read(OUT/'collisions_composition_only.json')
        self.assertEqual(len(comp),2)
        self.assertEqual([x['observations'] for x in comp if x['mixed_labels']],
                         [['027:SMA-mica-neutral','027:SMA-mica-acid']])
        self.assertTrue(all(not r['collision_retained_with_composition'] for r in read(OUT/'collision_comparison.json')))

    def test_08_missingness_all_cases_and_units(self):
        rows=read(OUT/'missingness_by_case.json')
        for r in rows:
            f=self.data['features'][r['case_id']]
            for name,(flag,keys) in PARAMS.items():
                self.assertEqual(r['missing_flags'][name],f[flag])
                self.assertEqual(r['values_as_reported'][name],{k:f[k] for k in keys})
            if f['concentration_dimension']=='mass_per_volume':
                self.assertIsNone(f['concentration_molar_um']);self.assertFalse(r['missing_flags']['concentration'])
            if f['concentration_dimension']=='molar':
                self.assertIsNone(f['concentration_mass_mg_ml']);self.assertFalse(r['missing_flags']['concentration'])
        expected={'ph':6,'temperature':12,'concentration':5,'nacl':13,'ionic_strength':30}
        for k,v in expected.items():self.assertEqual(sum(r['missing_flags'][k] for r in rows),v)
        conc=[r for r in rows if r['missing_flags']['concentration']]
        self.assertEqual(len({r['pattern_id'] for r in conc}),1)
        self.assertEqual(sum(r['label']=='conditional_negative' for r in conc),3)

    def test_09_confounding_reasons_have_local_evidence(self):
        rows=read(OUT/'confounding_limitations.json')
        ids=[]
        for r in rows:
            ids.extend(r['case_ids']);self.assertIn(f"N={r['n_cases']}",r['specific_reason'])
            self.assertIn(r['source'],r['specific_reason']);self.assertIn(r['group_primary'],r['specific_reason'])
            self.assertTrue(r['reason_codes']);self.assertTrue(r['needed_contrast'])
            self.assertEqual(r['n_cases'],r['positive']+r['conditional_negative'])
        self.assertEqual(sorted(ids),sorted(self.data['features']))
        hct=[r for r in rows if 'CONCENTRATION_MISSING_COSEGREGATES_WITH_SHORT_HCT_PROTOCOL' in r['reason_codes']]
        self.assertEqual([(r['n_cases'],r['positive'],r['conditional_negative']) for r in hct],[(5,2,3)])

    def test_10_frozen_rule_counts_and_train_paths(self):
        arts={r['fit_id']:r for r in read(PROJECT/'data/reviews/007/results/model_artifacts.json') if r['view']=='full'}
        rows=read(OUT/'frozen_rule_audit.json');paths=read(OUT/'frozen_training_paths.json')
        self.assertEqual(len(rows),48)
        for model in ['stump_rule','shallow_tree']:
            self.assertEqual(sum(r['uses_concentration_is_missing'] for r in rows if r['model']==model),15)
        for r in rows:
            art=arts[r['fit_id']]
            self.assertEqual(r['state_sha256'],art['state_sha256']);self.assertFalse(r['refitted'])
        self.assertEqual(len(paths),sum(len(a['train_case_ids']) for a in arts.values()))
        for r in paths:
            self.assertIn(r['case_id'],arts[r['fit_id']]['train_case_ids'])
            for decision in r['path']:
                node=arts[r['fit_id']]['nodes'][decision['node']]
                self.assertEqual(decision['feature'],node['feature'])

    def test_11_release_inventory_accounting_and_no_admission(self):
        records=read(OUT/'release_record_inventory.json');assays=read(OUT/'release_assay_inventory.json')
        self.assertEqual(len(records),6533);self.assertEqual(len(assays),218)
        self.assertEqual(sum(r['experimental_label']=='non-amyloid' for r in records),3064)
        self.assertFalse(any(r['admission'] for r in records));self.assertFalse(any(r['new_admission'] for r in assays))
        q=read(OUT/'candidate_expansion_queue.json')
        self.assertEqual(len(q),34);self.assertEqual(sum(r['source_label']=='conditional_negative' for r in q),3)
        self.assertTrue(all(r['needed_for_admission'] and r['stage008_proposal']=='DEFER' for r in q))
        new=read(OUT/'new_assay_review_queue.json')
        self.assertEqual({r['observation_id'] for r in new},{'027:SB-pH2','027:alpha-caseins-acid'})
        self.assertTrue(all(r['needed_for_admission'] for r in new))

    def test_12_admission_gate_positive_and_negative_controls(self):
        complete={k:True for k in ['material_resolved','negative_direct_endpoint','window_linked_to_arm',
                                  'same_arm_verified','group_audit_complete','no_old_component_overlap']}
        self.assertTrue(admission_gate(complete)['eligible_new_independent_group'])
        for key in complete:
            for v in [False,None]:
                decision=admission_gate({**complete,key:v})
                self.assertFalse(decision['eligible_new_independent_group']);self.assertIn(key,decision['missing_requirements'])

    def test_13_graph_transitivity_bridges_and_candidate_views(self):
        nodes=['oldA','oldB','newA','newB','isolated']
        edges=[('oldA','newA'),('newA','newB'),('newB','oldB')]
        self.assertEqual(components(nodes,edges),[['isolated'],['newA','newB','oldA','oldB']])
        rows=read(OUT/'candidate_alignment_audit.json')
        self.assertEqual(len(rows),186)
        self.assertEqual(sum(r['status']=='unresolved_sequence_view' for r in rows),93)
        for r in rows:
            if r['status']=='all_optima_checked':
                self.assertGreaterEqual(r['optimal_count'],1)
                self.assertEqual(r['sequence_edge'],r['passing_optima']==r['optimal_count'])
        groups=read(OUT/'candidate_component_audit.json')
        self.assertFalse(any(r['independence_certified'] for r in groups))
        beta=[r for r in groups if r['candidate']=='029:B2M54-screen']
        self.assertEqual(sorted(len(r['old_cases']) for r in beta),[3,5])
        lal=[r for r in groups if r['candidate'].startswith('027:LALBA')]
        self.assertTrue(all(len(r['component_members'])==2 for r in lal))

    def test_14_matching_unknowns_units_and_window_controls(self):
        self.assertEqual(compare_conditions({'ph':None},{'ph':None})['status'],'insufficient_information')
        self.assertEqual(compare_conditions({'ph':7},{'ph':7})['status'],'matched_as_reported')
        self.assertEqual(compare_conditions({'concentration_dimension':'molar'},{'concentration_dimension':'mass_per_volume'})['status'],'not_comparable')
        r=compare_conditions({'min':24,'max':48},{'min':30,'max':50})
        self.assertEqual(r['different_fields'],['max','min'])
        rows=read(OUT/'matched_conditions_plan.json');self.assertEqual(len(rows),10)
        self.assertTrue(all(r['status']!='matched_as_reported' for r in rows))
        h=next(r for r in read(OUT/'matched_group_coverage.json') if r['opposite_label_pairs']==0)
        self.assertIn('C-f75cac6e57b11abf',h['case_ids'])

    def test_15_no_fit_calls_or_readiness_promotion(self):
        for p in (ROOT/'scripts/stage008').glob('*.py'):
            if p.name=='test_008.py':continue
            tree=ast.parse(p.read_text())
            for node in ast.walk(tree):
                if isinstance(node,ast.Call) and isinstance(node.func,ast.Attribute):
                    self.assertNotIn(node.func.attr,{'fit','fit_transform','partial_fit','predict','predict_proba'})
        s=read(OUT/'summary.json');self.assertFalse(s['training_ready']);self.assertFalse(s['model_fit_performed'])
        for stage in ['003','004','005','006','007']:
            with self.assertRaises(ValueError):protect(PROJECT,PROJECT/'data/reviews'/stage/'results')

    def test_16_full_rebuild_with_training_and_test_metric_guards(self):
        import sklearn.tree
        def no_fit(*args,**kwargs):raise AssertionError('Training forbidden in 008')
        import common_008
        original_read=common_008.read
        def guarded_read(path):
            text=str(path)
            if '/007/results/' in text and any(k in Path(path).name for k in ['predictions','metrics','comparison','ablation']):
                raise AssertionError('Outer-test result consumed by stage008')
            return original_read(path)
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)
            with patch.object(sklearn.tree.DecisionTreeClassifier,'fit',side_effect=no_fit) as guard, patch('common_008.read',side_effect=guarded_read), patch('audit_008.read',side_effect=guarded_read), patch('expansion_008.read',side_effect=guarded_read):
                build(PROJECT,out);report(PROJECT,out);guard.assert_not_called()
            names=[p.name for p in out.iterdir() if p.is_file()]
            self.assertTrue(names)
            for name in names:self.assertEqual((out/name).read_bytes(),(OUT/name).read_bytes(),name)
        verify(PROJECT)


if __name__=='__main__':unittest.main(verbosity=2)
