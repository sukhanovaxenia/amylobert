"""Self-check of evidence boundaries, immutable inputs and reproducible proposals."""
from pathlib import Path
import hashlib, importlib.util, json, sys, tempfile, unittest
sys.dont_write_bytecode=True
D=Path(__file__).resolve().parents[4]/'data/reviews/013/step6_helix8520484'
def read(n):return json.loads((D/n).read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
b=read('baseline.json');P=Path(b['project_root'])
spec=importlib.util.spec_from_file_location('build_step6',D/'build_step6.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
class Audit(unittest.TestCase):
 def test_01_frozen_reviews_code_release(self):
  for rel,h in {**b['frozen_review_files_sha256'],**b['code_config_sha256']}.items():self.assertEqual(sha(P/rel),h,rel)
  for rel,h in b['release_sha256'].items():self.assertEqual(sha(P.parent/'amylodb/data/releases/amylodb-2026.12.03.graph1'/rel),h,rel)
  for path,h in b['additional_readonly_sources_sha256'].items():self.assertEqual(sha(Path(path)),h,path)
  self.assertEqual(sha(D.parent/'finalization/input/README_before013.md'),b['readme_sha256'])
 def test_02_manifest_full_pdf(self):
  names=[]
  for line in (D/'SHA256SUMS').read_text().splitlines():
   h,n=line.split('  ',1);self.assertEqual(sha(D/n),h,n);names.append(n)
  self.assertEqual(set(names),{str(f.relative_to(D)) for f in D.rglob('*') if f.is_file() and f.name!='SHA256SUMS' and '__pycache__' not in f.parts})
  self.assertTrue((D/'sources/8520484.pdf').read_bytes().startswith(b'%PDF'))
  access=read('source_access_log.json');self.assertEqual(sha(D/access[0]['local_file']),access[0]['sha256'])
  self.assertFalse(access[1]['used_for_evidence']);self.assertFalse(access[2]['used_for_material_verification'])
 def test_03_population_and_original_rows(self):
  rows=read('proposed_passport_updates.json');self.assertEqual(len(rows),12);self.assertEqual(len({r['sequence'] for r in rows}),12)
  identities={(r['record_id'],r['sequence']) for r in rows}
  for n in ['sources/prior-passports.json','sources/release-rows.json']:self.assertEqual(identities,{(r['record_id'],r['sequence']) for r in read(n)})
  workbook=read('sources/cpad-workbook-rows.json');self.assertEqual(sha(Path(workbook['source'])),workbook['sha256'])
  for x in workbook['rows']:
   r=next(r for r in rows if r['record_id']==x['record_id']);f=x['fields']
   self.assertEqual(f['Peptide'],r['sequence']);self.assertEqual(f['Length'],len(r['sequence']));self.assertEqual(f['Length'],r['sequence_length'])
   self.assertEqual(str(f['PMID']),'8520484');self.assertEqual(f['Classification'],'Non-amyloid');self.assertEqual(f['Source (Waltz-DB,CPAD,AmyLoad,Waltz)'],'AmyLoad')
   self.assertEqual(int(f['Entry'].split('-')[1]),x['excel_row']-1)
 def test_04_seven_assayed_five_comparative(self):
  rows=read('proposed_passport_updates.json');direct=[r for r in rows if r['assayed_sequence_verified']]
  self.assertEqual({r['record_id'] for r in direct},{'CPAD_1769','CPAD_1770','CPAD_1781','CPAD_1814','CPAD_1818','CPAD_1868','CPAD_1896'})
  for r in direct:self.assertEqual(r['sequence'],r['source_sequence_context'])
  for r in rows:
   if not r['assayed_sequence_verified']:
    self.assertEqual(r['cd_condition_context'],[]);self.assertIsNone(r['synthesis_context']);self.assertEqual(r['source_sequence_context_type'],'parent_segment_only')
  mismatch=[r for r in rows if r['source_row_status']=='comparative_chain_not_exact'];self.assertEqual(len(mismatch),3)
  for r in mismatch:self.assertNotEqual(r['sequence'],r['source_sequence_context']);self.assertFalse(r['assayed_material_verified'])
 def test_05_assay_scope_not_amyloid_label(self):
  methods=read('method_scope_audit.json');self.assertTrue(all(not r['is_negative_fibril_endpoint'] for r in methods))
  self.assertFalse(methods[1]['aggregation_not_studied_claim'])
  for r in read('proposed_passport_updates.json'):
   self.assertFalse(r['negative_direct_endpoint_verified']);self.assertFalse(r['amyloid_positive_verified']);self.assertFalse(r['no_aggregation_verified']);self.assertFalse(r['catalogue_label_meaning_verified'])
   self.assertFalse(r['source_row_and_label_verified']);self.assertIsNone(r['catalogue_label_generation_rule'])
 def test_06_branch_specific_cd_controls(self):
  rows={r['record_id']:r for r in read('proposed_passport_updates.json')}
  for rid,r in rows.items():
   if not r['assayed_sequence_verified']:continue
   water,tfe=r['cd_condition_context'];self.assertEqual(water['pH'],2.5 if rid=='CPAD_1770' else 7)
   self.assertEqual(water['concentration_value'],10 if rid=='CPAD_1818' else 500)
   self.assertEqual((tfe['pH'],tfe['concentration_value'],tfe['temperature_C']),(7,20,5))
   for c in r['cd_condition_context']:self.assertIsNone(c['incubation_duration']);self.assertFalse(c['amyloid_endpoint']);self.assertEqual(c['concentration_unit'],'uM')
  self.assertIn('Table2',rows['CPAD_1818']['aggregation_caveat']);self.assertIn('pH2.5',rows['CPAD_1770']['aggregation_caveat'])
  self.assertNotEqual(rows['CPAD_1772']['source_peptide_label'],'p21-A')
 def test_07_no_window_or_chemistry_imputation(self):
  for r in read('proposed_passport_updates.json'):
   for k in ['seq_effective','modifications','observation_window','pH','temperature','concentration_value','concentration_unit','buffer_salts','agitation','seeding']:self.assertIsNone(r[k],(r['record_id'],k))
   self.assertFalse(r['arm_window_verified']);self.assertFalse(r['chemical_form_verified']);self.assertFalse(r['assayed_material_verified'])
   if r['record_id']=='CPAD_1770':self.assertEqual((r['n_terminus'],r['c_terminus']),('free','free'))
   else:self.assertIsNone(r['n_terminus']);self.assertIsNone(r['c_terminus'])
 def test_08_proposals_do_not_apply_decisions(self):
  prior={r['record_id']:r for r in read('sources/prior-passports.json')}
  for r in read('proposed_passport_updates.json'):
   self.assertEqual(r['decision'],prior[r['record_id']]['decision']);self.assertEqual(r['decision'],'DEFER')
   self.assertEqual(r['proposed_decision'],m.PROPOSAL)
   self.assertFalse(any(r[k] for k in ['decision_applied','label_changed','pilot_admissible','provenance_transferred_from_graph_or_sequence']))
 def test_09_graph_absence_is_not_independence(self):
  for n in ['sources/context_path_witnesses.json','sources/joint_overlap_audit.json']:
   rows=read(n);self.assertEqual(len(rows),24);self.assertEqual({r['contour'] for r in rows},{'group_primary','group_conservative_ig'})
   for r in rows:
    if 'independence_certified' in r:self.assertEqual(r['independence_certified'],'false');self.assertEqual(r['context_path_to_development'],'')
    else:self.assertEqual(r['no_overlap_certified'],'false');self.assertEqual(r['known_context_overlap'],'false');self.assertEqual(r['assayed_graph_complete'],'false')
  for r in read('proposed_passport_updates.json'):self.assertFalse(r['no_overlap_in_both_contours_verified']);self.assertEqual(r['new_independent_group_count'],0)
 def test_10_status_and_totals(self):
  s=read('summary.json');self.assertEqual((s['records_reviewed'],s['direct_assayed_sequences'],s['comparative_context_records']),(12,7,5))
  self.assertEqual((s['cohort_experiments'],s['positive'],s['conditional_negative']),(30,25,5))
  self.assertFalse(any(s[k] for k in ['training_ready','model_fit_performed','decisions_applied','new_admissions','new_independent_groups','prior_packages_modified','stage_complete','priority1_summary_modified']))
  five=json.loads((P/'data/reviews/013/step5_waltz/five_task_summary.json').read_text())
  self.assertEqual(sum(r['records'] for r in five)+12,s['all_six_steps_records'])
  self.assertEqual(sum(r['proposed_exclusions'] for r in five)+12,s['all_six_steps_proposed_exclusions'])
  self.assertEqual(sum(r['proposed_defer'] for r in five),s['all_six_steps_defer'])
 def test_11_reproducibility(self):
  with tempfile.TemporaryDirectory() as t:
   m.build(Path(t))
   for n in m.GENERATED:self.assertEqual((D/n).read_bytes(),(Path(t)/n).read_bytes(),n)
if __name__=='__main__':unittest.main(verbosity=2)
