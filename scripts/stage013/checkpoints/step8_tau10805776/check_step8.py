"""Self-check of evidence boundaries, immutable inputs and reproducible audit."""
from pathlib import Path
import hashlib,importlib.util,json,sys,tempfile,unittest
from bs4 import BeautifulSoup
sys.dont_write_bytecode=True
D=Path(__file__).resolve().parents[4]/'data/reviews/013/step8_tau10805776'
def read(n):return json.loads((D/n).read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
b=read('baseline.json');P=Path(b['project_root'])
spec=importlib.util.spec_from_file_location('build_step8',D/'build_step8.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
class Audit(unittest.TestCase):
 def test_01_frozen_reviews_code_release(self):
  for rel,h in {**b['frozen_review_files_sha256'],**b['code_config_sha256']}.items():self.assertEqual(sha(P/rel),h,rel)
  for rel,h in b['release_sha256'].items():self.assertEqual(sha(P.parent/'amylodb/data/releases/amylodb-2026.12.03.graph1'/rel),h,rel)
  for path,h in b['additional_readonly_sources_sha256'].items():self.assertEqual(sha(Path(path)),h,path)
  self.assertEqual(sha(D.parent/'finalization/input/README_before013.md'),b['readme_sha256'])
 def test_02_manifest_and_source_assets(self):
  names=[]
  for line in (D/'SHA256SUMS').read_text().splitlines():
   h,n=line.split('  ',1);self.assertEqual(sha(D/n),h,n);names.append(n)
  self.assertEqual(set(names),{str(f.relative_to(D)) for f in D.rglob('*') if f.is_file() and f.name!='SHA256SUMS' and '__pycache__' not in f.parts})
  for r in read('source_access_log.json'):
   if 'local_file' in r:self.assertEqual(sha(D/r['local_file']),r['sha256'])
   if r.get('file')=='article.pdf':self.assertFalse(r['used_for_evidence']);self.assertIn('HTML',r['availability'])
  for name in ['pq09040290t1.jpg','pq0904029001.jpg','pq0904029003.jpg','pq0904029005.jpg','pq0904029007.jpg']:
   self.assertTrue((D/'sources'/name).read_bytes().startswith(b'\xff\xd8'))
 def test_03_population_preserved(self):
  rows=read('proposed_passport_updates.json');self.assertEqual(len(rows),16)
  ids={(r['record_id'],r['sequence']) for r in rows}
  for n in ['sources/prior-passports.json','sources/release-rows.json']:self.assertEqual(ids,{(r['record_id'],r['sequence']) for r in read(n)})
  wb=read('sources/cpad-workbook-rows.json');self.assertEqual(sha(Path(wb['source'])),wb['sha256']);self.assertEqual(len(wb['rows']),16)
  for r in wb['rows']:
   self.assertIn((r['record_id'],r['fields']['Peptide']),ids);self.assertEqual(str(r['fields']['PMID']),'10805776');self.assertEqual(r['fields']['Classification'],'Non-amyloid')
 def test_04_Table1_mapping_all_records(self):
  table=read('table1_transcription.json');self.assertEqual(len(table),21)
  rows=read('proposed_passport_updates.json');self.assertEqual({r['catalogue_candidate'] for r in table if r['catalogue_candidate']},{r['record_id'] for r in rows})
  self.assertEqual(sum(r['source_table_sequence_exact'] for r in rows),13)
  self.assertEqual(sum(r['assayed_sequence_verified'] for r in rows),12)
  for r in rows:
   self.assertEqual(r['table1_aggregation_sign'],'-')
   if r['source_table_sequence_exact']:self.assertEqual(r['sequence'],r['source_table_sequence'])
  self.assertEqual([r['sequence_display'] for r in table if r['aggregation_sign_raw']=='+'],['Q244...PGGGKVQIVYKPV...N368','NLKHQPGGGKVQIVYKPVDLSKVTSKCGSLGNIHHKPGGGQVE'])
  self.assertEqual(sum(r['aggregation_sign_raw']=='*' for r in table),3)
 def test_05_internal_source_conflict_not_autocorrection(self):
  c=read('sequence_conflict.json');self.assertEqual(c['catalogue'],c['Table1_image']);self.assertEqual(c['catalogue'],'GQVEVSKE');self.assertEqual(c['Fig5E_caption'],'GQVEVKSE')
  self.assertFalse(c['sequence_correction_applied']);self.assertFalse(c['preferred_context_is_material_verification'])
  soup=BeautifulSoup((D/'sources/article.html').read_text(),'html.parser');caption=soup.select_one('#F5').get_text('',strip=True)
  self.assertIn('GQVEVKSE',caption);self.assertNotIn('GQVEVSKE',caption)
  r=next(r for r in read('proposed_passport_updates.json') if r['record_id']=='CPAD_1505')
  self.assertFalse(r['assayed_sequence_verified']);self.assertFalse(r['catalogue_error_proven']);self.assertIsNone(r['proposed_sequence_correction']);self.assertEqual(r['sequence'],'GQVEVSKE')
 def test_06_K19_excerpt_is_not_short_peptide(self):
  rows={r['record_id']:r for r in read('proposed_passport_updates.json')}
  for rid in m.MUTANTS:
   r=rows[rid];self.assertIn('Q244...',r['source_table_sequence']);self.assertIn('...N368',r['source_table_sequence'])
   self.assertFalse(r['source_table_sequence_exact']);self.assertFalse(r['assayed_sequence_verified']);self.assertTrue(r['source_construct_negative_EM_verified']);self.assertEqual(r['source_construct_negative_EM_window'],'24 h')
   self.assertFalse(r['negative_direct_endpoint_verified']);self.assertIsNone(r['observation_window']);self.assertIsNone(r['seq_effective'])
  self.assertEqual([len(rows[r]['sequence']) for r in m.MUTANTS],[10,13,13])
 def test_07_CD_does_not_establish_negative_morphology(self):
  rows={r['record_id']:r for r in read('proposed_passport_updates.json')}
  for rid,seq in m.CD.items():
   c=rows[rid]['cd_context'];self.assertEqual(c['source_sequence'],seq);self.assertEqual(c['concentration_value'],50);self.assertEqual(c['concentration_unit'],'uM');self.assertEqual(c['heparin_uM'],[0,50])
   self.assertFalse(c['is_direct_negative_morphology']);self.assertFalse(c['TFE_for_E_verified']);self.assertIsNone(c['pH']);self.assertIsNone(c['observation_window'])
   self.assertEqual(c['applies_to_catalogue_chain'],rid!='CPAD_1505')
 def test_08_digestion_and_generic_times_not_assigned(self):
  rows=read('proposed_passport_updates.json');prep=[r for r in rows if r['preparation_context']];self.assertEqual(len(prep),10)
  self.assertEqual(sum(r['preparation_context']['pH']==4.0 for r in prep),3);self.assertEqual(sum(r['preparation_context']['pH']==7.8 for r in prep),4);self.assertEqual(sum(r['preparation_context']['pH']==8.4 for r in prep),3)
  for r in rows:
   for k in ['observation_window','seq_effective','n_terminus','c_terminus','pH','temperature','concentration_value','concentration_unit','buffer_salts','agitation','seeding']:self.assertIsNone(r[k])
   self.assertFalse(r['arm_window_verified']);self.assertFalse(r['negative_direct_endpoint_verified'])
  for r in read('method_window_audit.json'):self.assertFalse(r['transfer_to_catalogue_negative_EM'])
 def test_09_graph_context_and_decisions(self):
  paths=read('sources/context_path_witnesses.json');self.assertEqual(len(paths),32);self.assertEqual({r['contour'] for r in paths},{'group_primary','group_conservative_ig'})
  for r in paths:self.assertTrue(json.loads(r['context_path_to_development'])[-1].startswith('C-'));self.assertEqual(r['provenance_transferred'],'false')
  for r in read('proposed_passport_updates.json'):
   self.assertEqual(r['decision'],'DEFER');self.assertEqual(r['proposed_decision'],'DEFER');self.assertFalse(any(r[k] for k in ['decision_applied','sequence_changed','label_changed','pilot_admissible','no_overlap_in_both_contours_verified','provenance_transferred_from_graph_or_sequence']))
 def test_10_totals_and_no_training(self):
  s=read('summary.json');self.assertEqual((s['records_reviewed'],s['exact_full_chain_Table1_matches'],s['K19_construct_excerpts']),(16,13,3))
  self.assertEqual((s['cohort_experiments'],s['positive'],s['conditional_negative']),(30,25,5));self.assertFalse(any(s[k] for k in ['training_ready','model_fit_performed','decisions_applied','new_admissions','new_independent_groups','prior_packages_modified','stage_complete']))
  ids=[]
  for folder in ['step1_amylome','step2_ache','step3_galectin7','step4_myoc','step5_waltz','step6_helix8520484','step7_stviie14691246']:
   ids.extend(r['record_id'] for r in json.loads((P/'data/reviews/013'/folder/'proposed_passport_updates.json').read_text()))
  ids.extend(r['record_id'] for r in read('proposed_passport_updates.json'));self.assertEqual(len(ids),436);self.assertEqual(len(set(ids)),436)
  old=json.loads((P/'data/reviews/013/step7_stviie14691246/summary.json').read_text());self.assertEqual(s['all_eight_steps_defer'],old['all_seven_steps_defer']+16);self.assertEqual(s['all_eight_steps_proposed_exclusions'],14)
 def test_11_reproducibility(self):
  with tempfile.TemporaryDirectory() as t:
   m.build(Path(t))
   for n in m.GENERATED:self.assertEqual((D/n).read_bytes(),(Path(t)/n).read_bytes(),n)
if __name__=='__main__':unittest.main(verbosity=2)
