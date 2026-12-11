"""No-fit verification of010 full-inventory screening and context graph."""
import copy
import json
import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import screen_010 as s
PROJECT=Path(os.environ.get('AMYLOBERT_PROJECT',s.read(s.PACKAGE/'input/baseline.json')['project_root']))


class Stage010(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp=tempfile.TemporaryDirectory();cls.out=Path(cls.tmp.name)/'results'
        cls.summary=s.build(PROJECT,cls.out)
        cls.policy=s.read(s.ROOT/'configs/stage010/screen_policy.json')
        cls.passport=s.read(s.PACKAGE/'input/source_passports.json')[0]
        cls.access=s.read(s.PACKAGE/'input/source_access.json')

    @classmethod
    def tearDownClass(cls):cls.tmp.cleanup()

    def test_frozen_inputs_and_failure(self):
        self.assertEqual(s.verify(PROJECT),{'frozen_review_files':295,'old_code_files':29,'release_files':21})
        original=s.sha
        base=s.read(s.PACKAGE/'input/baseline.json')
        for field in ['frozen_review_files_sha256','old_code_sha256','release_sha256']:
            rel=next(iter(base[field]));root=PROJECT if field!='release_sha256' else PROJECT.parent/'amylodb/data/releases/amylodb-2026.12.03.graph1'
            with patch.object(s,'sha',side_effect=lambda p:'bad' if Path(p)==root/rel else original(p)):
                with self.assertRaises(ValueError):s.verify(PROJECT)

    def test_whole_population_and_accounting(self):
        a=self.summary
        self.assertEqual(sum(a['record_screen_counts'].values()),6533)
        self.assertEqual(sum(a['assay_screen_counts'].values()),218)
        self.assertEqual(a['negative_records'],3064)
        self.assertEqual(a['negative_record_source_pmids_available'],0)
        self.assertEqual(a['assay_screen_counts'],{'not_negative_assay':203,'different_endpoint':5,'already_in_development_cohort':5,'excluded_undefined_assayed_material':4,'priority_defined_material':1})
        self.assertEqual((a['cohort_n'],a['positive'],a['conditional_negative']),(30,25,5))
        self.assertFalse(a['model_fit_performed']);self.assertFalse(a['training_ready']);self.assertEqual(a['new_admissions'],0)

    def test_defined_material_not_reference_or_mixture(self):
        seq={'sequence':'LSFSKD','sequence_status':'complete_assayed_peptide'}
        self.assertTrue(s.material('fixture',[seq],None,self.policy)[0])
        self.assertFalse(s.material('027:alpha-caseins-acid',[seq],None,self.policy)[0])
        self.assertFalse(s.material('fixture',[seq],{'material_form':'hydrolysate','assayed_sequence':'LSFSKD'},self.policy)[0])
        ref=dict(seq,sequence_status='mature_reference')
        self.assertFalse(s.material('fixture',[ref],None,self.policy)[0])
        self.assertFalse(s.material('fixture',[],None,self.policy)[0])
        self.assertFalse(s.material('fixture',[seq,seq],None,self.policy)[0])
        self.assertFalse(s.material('fixture',[dict(seq,sequence='LSXSKD')],None,self.policy)[0])

    def test004_blank_is_not_automatic_sequence_disproof(self):
        reviewed={'assayed_sequence':'','material_form':'synthetic_or_mature_peptide'}
        self.assertTrue(s.material('029:B2M54-screen',[{'sequence':'LSFSKD','sequence_status':'complete_assayed_peptide'}],reviewed,self.policy)[0])
        self.assertFalse(s.material('fusion',[{'sequence':'LSFSKD','sequence_status':'complete'}],reviewed,self.policy)[0])

    def complete_fixture(self):
        p=copy.deepcopy(self.passport);f=p['fields']
        for k in ['negative_direct_endpoint','same_arm_verified','window_linked_to_arm']:
            f[k].update(value=True,status='verified_primary_source')
        for k in ['obs_time_min_h','obs_time_max_h']:f[k].update(value=24,status='verified_primary_source')
        return p

    def test_admission_positive_control_and_actual_defer(self):
        fixture=self.complete_fixture()
        gates=s.evidence_gates(fixture,self.access)
        self.assertEqual(s.classify(True,gates,False,True),'candidate_independent_negative_group')
        self.assertEqual(s.classify(True,gates,True,True),'candidate_existing_group_or_bridge')
        self.assertEqual(s.classify(False,gates,False,True),'defer_incomplete_evidence')
        self.assertEqual(s.classify(True,gates,False,False),'defer_incomplete_evidence')
        self.assertFalse(s.evidence_gates(self.passport,self.access)['window_linked_to_arm'])
        self.assertFalse(s.evidence_gates(self.passport,self.access)['negative_direct_endpoint_reverified'])

    def test_foreign_endpoint_window_and_dye_time_rejected(self):
        for field in ['negative_direct_endpoint','same_arm_verified','window_linked_to_arm','obs_time_min_h','obs_time_max_h']:
            p=self.complete_fixture();p['fields'][field]['arm_id']='other_positive_arm'
            self.assertEqual(s.classify(True,s.evidence_gates(p,self.access),False,True),'defer_incomplete_evidence')
        for role in ['dye_window','grid_preparation','lag_phase']:
            p=self.complete_fixture();p['fields']['obs_time_min_h']['measurement_role']=role
            self.assertFalse(s.evidence_gates(p,self.access)['window_linked_to_arm'])
        p=self.complete_fixture();p['fields']['obs_time_min_h']['value']=48
        self.assertFalse(s.evidence_gates(p,self.access)['window_linked_to_arm'])

    def test_restricted_source_not_absence(self):
        access=copy.deepcopy(self.access)
        for a in access:a['status']='access_restricted'
        gates=s.evidence_gates(self.complete_fixture(),access)
        self.assertFalse(gates['source_available'])
        self.assertEqual(s.classify(True,gates,False,True),'defer_incomplete_evidence')
        self.assertTrue(s.evidence_gates(self.complete_fixture(),self.access)['source_available'])

    def test_shortlist_existing_beta2m_ig_overlap(self):
        rows=s.read(self.out/'shortlist.json');self.assertEqual(len(rows),1)
        x=rows[0];self.assertEqual((x['candidate_id'],x['assayed_sequence']),('029:B2M54-screen','LSFSKD'))
        self.assertEqual(x['classification'],'candidate_existing_group_or_bridge')
        self.assertEqual(x['evidence_status'],'defer_incomplete_evidence')
        self.assertIsNone(x['observation_window_h'])
        metadata={r['case_id']:r for r in s.read(PROJECT/'data/reviews/005/results/metadata.json')}
        links={r['contour']:r for r in x['group_links']}
        self.assertTrue(all(r['no_old_component_overlap'] is False for r in links.values()))
        self.assertFalse(any('SMA' in metadata[c]['observation_id'] for c in links['group_primary']['old_cases']))
        self.assertTrue(any('SMA' in metadata[c]['observation_id'] for c in links['group_conservative_ig']['old_cases']))

    def test_context_coverage_and_no_fake_independence(self):
        nodes=s.read(self.out/'joint_nodes.json');pairs=s.read(self.out/'joint_pair_audit.json')
        self.assertEqual((len(nodes),len(pairs)),(72,2556))
        self.assertEqual(sum(n['role']=='deferred004' for n in nodes),34)
        self.assertEqual(sum(p['sequence_edge'] is None for p in pairs),2091)
        self.assertEqual(len(s.read(self.out/'deferred_context_inventory.json')),34)
        self.assertIn('027:SB-pH2',{x['node_id'] for x in nodes})
        self.assertIn('027:alpha-caseins-acid',{x['node_id'] for x in nodes})
        self.assertTrue(all(not r['graph_audit_complete'] for r in s.read(self.out/'joint_overlap_audit.json')))

    def test_transitive_insulin_and009_bridges(self):
        rows=s.read(self.out/'joint_overlap_audit.json')
        for contour in ['group_primary','group_conservative_ig']:
            for node in ['INS-isolated-A','027:alpha-caseins-acid','CTX010:screen_full_insulin']:
                x=next(r for r in rows if r['node_id']==node and r['contour']==contour)
                self.assertTrue(x['old_cases'],node)
        self.assertEqual(s.components(['a','b','c'],[('a','b'),('b','c')]),[['a','b','c']])

    def test_no_short_alignment_glue(self):
        rows=s.read(self.out/'joint_pair_audit.json')
        relevant=[x for x in rows if '029:B2M54-screen' in [x['a'],x['b']]]
        self.assertEqual(len(relevant),71)
        self.assertFalse(any(x['sequence_edge'] is True for x in relevant))
        self.assertTrue(any(any(r['rule']=='identical_assayed_sequence' for r in x['reasons']) for x in relevant))

    def test_reproducibility_and_no_model_io(self):
        original=s.read
        def guarded(path):
            if '/007/' in str(path):raise AssertionError('No model evaluation input')
            return original(path)
        with patch.object(s,'read',side_effect=guarded):
            new=Path(self.tmp.name)/'repeat';s.build(PROJECT,new)
        expected={f.name:s.sha(f) for f in self.out.iterdir()}
        self.assertEqual(expected,{f.name:s.sha(f) for f in new.iterdir()})
        sealed=s.PACKAGE/'results'
        if sealed.exists():
            self.assertEqual(expected,{f.name:s.sha(f) for f in sealed.iterdir()})
        self.assertFalse(any(k in s.__dict__ for k in ['sklearn','torch','tensorflow']))

    def test_protect_frozen_paths_and_existing_output(self):
        with self.assertRaises(ValueError):s.build(PROJECT,PROJECT/'data/reviews/009/results')
        with self.assertRaises(ValueError):s.build(PROJECT,self.out)

    def test_manifests(self):
        for name,root in [('SHA256SUMS',s.PACKAGE),('PROJECT_SHA256SUMS',s.ROOT)]:
            p=s.PACKAGE/name
            if p.exists():
                for line in p.read_text().splitlines():
                    expected,rel=line.split('  ',1);self.assertEqual(s.sha(root/rel),expected,rel)


if __name__=='__main__':unittest.main(verbosity=2)
