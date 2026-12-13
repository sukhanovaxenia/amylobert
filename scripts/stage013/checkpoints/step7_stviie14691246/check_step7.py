"""Evidence boundaries, immutable source checks, table-footnote controls, reproducibility."""
from pathlib import Path
import csv,hashlib,importlib.util,json,sys,tempfile,unittest
from bs4 import BeautifulSoup
sys.dont_write_bytecode=True
D=Path(__file__).resolve().parents[4]/'data/reviews/013/step7_stviie14691246'
def read(n):return json.loads((D/n).read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
b=read('baseline.json');P=Path(b['project_root'])
spec=importlib.util.spec_from_file_location('build_step7',D/'build_step7.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
class Audit(unittest.TestCase):
 def test_01_frozen_reviews_code_release(self):
  for rel,h in {**b['frozen_review_files_sha256'],**b['code_config_sha256']}.items():self.assertEqual(sha(P/rel),h,rel)
  for rel,h in b['release_sha256'].items():self.assertEqual(sha(P.parent/'amylodb/data/releases/amylodb-2026.12.03.graph1'/rel),h,rel)
  for path,h in b['additional_readonly_sources_sha256'].items():self.assertEqual(sha(Path(path)),h,path)
  self.assertEqual(sha(D.parent/'finalization/input/README_before013.md'),b['readme_sha256'])
 def test_02_manifest_and_article_not_challenge(self):
  names=[]
  for line in (D/'SHA256SUMS').read_text().splitlines():
   h,n=line.split('  ',1);self.assertEqual(sha(D/n),h,n);names.append(n)
  self.assertEqual(set(names),{str(f.relative_to(D)) for f in D.rglob('*') if f.is_file() and f.name!='SHA256SUMS' and '__pycache__' not in f.parts})
  for name,tid in [('pmc','tbl1'),('prep','t1')]:
   soup=BeautifulSoup((D/f'sources/{name}.html').read_text(),'html.parser');self.assertIsNotNone(soup.select_one('#'+tid));self.assertIn('Fibril Sample Preparation',soup.get_text())
  log=read('source_access_log.json')
  self.assertEqual(sum(r.get('full_text_read',False) for r in log),2)
  for r in log:
   if r.get('file','').endswith('.pdf'):self.assertFalse(r['used_as_article_evidence'])
 def test_03_exact_Table1_snapshot_and_cells(self):
  soup=BeautifulSoup((D/'sources/pmc.html').read_text(),'html.parser')
  cells=[[c.get_text('',strip=True) for c in tr.find_all(['td','th'],recursive=False)] for tr in soup.select('#tbl1 tr')][2:]
  self.assertEqual(cells,read('sources/table1_cells.json'));self.assertEqual((len(cells),len(cells[0])),(22,13))
  primary=read('primary_table1_cells.json');self.assertEqual(len(primary),132);self.assertEqual(len({r['primary_cell_id'] for r in primary}),132)
  self.assertEqual(sum(r['negative_direct_endpoint_verified'] for r in primary),59)
  self.assertFalse(any('C' in r['seq_primary'] for r in primary))
 def test_04_population_and_database_pairing(self):
  rows=read('proposed_passport_updates.json');self.assertEqual(len(rows),242);self.assertEqual(len({r['sequence'] for r in rows}),121)
  identities={(r['record_id'],r['sequence']) for r in rows}
  for n in ['sources/prior-passports.json','sources/release-rows.json']:self.assertEqual(identities,{(r['record_id'],r['sequence']) for r in read(n)})
  for seq in {r['sequence'] for r in rows}:
   self.assertEqual({r['source_db'] for r in rows if r['sequence']==seq},{'CPAD','WALTZ-DB'})
  wb=read('sources/cpad-workbook-rows.json');self.assertEqual(sha(Path(wb['source'])),wb['sha256']);self.assertEqual(len(wb['rows']),121)
  for r in wb['rows']:
   f=r['fields'];self.assertIn((r['record_id'],f['Peptide']),identities);self.assertEqual(str(f['PMID']),'16537487');self.assertEqual(f['Classification'],'Non-amyloid')
 def test_05_backbone_exceptions_not_transferred(self):
  cells=read('primary_table1_cells.json')
  for r in cells:
   if r['source_row_label'].startswith(('Asp-','Glu-')) and r['position']<6:
    self.assertEqual(r['backbone'],'STVIIT');self.assertEqual(r['seq_primary'][-1],'T');self.assertEqual(r['pH'],7.4);self.assertEqual(r['chemistry_class'],'both_protected')
  for seq in ['STDIIE','STVDIE','STVIDE']:
   found=[r for r in cells if r['seq_primary']==seq];self.assertEqual(len(found),1);self.assertTrue(found[0]['source_row_label'].startswith('Asp0'));self.assertEqual(found[0]['pH'],2.6)
  self.assertEqual([r['source_row_label'] for r in cells if r['seq_primary']=='STVIEE'],['Glu0(+1)'])
 def test_06_signs_dagger_and_CD_are_distinct(self):
  cells=read('primary_table1_cells.json');dagger=[r for r in cells if r['dagger']]
  self.assertEqual({r['seq_primary'] for r in dagger},{'STVIIG','STWIIE'})
  for r in dagger:self.assertEqual(r['pH'],7.4);self.assertTrue(r['positive_fibrils_verified']);self.assertFalse(r['negative_direct_endpoint_verified'])
  for r in cells:
   self.assertEqual(r['negative_direct_endpoint_verified'],r['em_sign_raw']=='-');self.assertFalse(r['aggregation_absent_verified']);self.assertFalse(r['amorphous_aggregates_verified'])
   self.assertFalse(r['individual_negative_micrograph_available']);self.assertEqual(r['observation_window_raw'],'1 month');self.assertIsNone(r['observation_days'])
 def test_07_chemistry_ambiguities_and_conditions(self):
  for r in read('primary_table1_cells.json'):
   for k in ['concentration_value','concentration_unit','buffer_salts','agitation','seeding','temperature_C']:self.assertIsNone(r[k])
   self.assertEqual(r['temperature_category'],'room_temperature')
   if r['source_row_label'].startswith('His0'):self.assertIsNone(r['pH']);self.assertIsNone(r['seq_effective']);self.assertIsNone(r['n_terminus'])
   if r['chemistry_class']=='both_protected':self.assertEqual(r['n_terminus'],'protected_unspecified');self.assertIsNone(r['seq_effective'])
   if r['chemistry_class']=='both_free':self.assertEqual(r['seq_effective'],r['seq_primary'])
 def test_08_candidate_vs_verified_passport(self):
  rows=read('proposed_passport_updates.json');matched=[r for r in rows if r['primary_table_sequence_match_verified']]
  self.assertEqual(len(matched),96);self.assertEqual(len({r['sequence'] for r in matched}),48)
  for r in rows:
   self.assertEqual(r['decision'],'DEFER');self.assertEqual(r['proposed_decision'],'DEFER')
   self.assertFalse(any(r[k] for k in ['decision_applied','label_changed','pilot_admissible','catalogue_arm_assignment_verified','assayed_material_verified','negative_direct_endpoint_verified','arm_window_verified','source_row_and_label_verified','provenance_transferred_from_graph_or_sequence']))
   for k in ['seq_effective','observation_window','pH','concentration_value','buffer_salts']:self.assertIsNone(r[k])
   self.assertEqual(bool(r['candidate_primary_cell_ids']),r['primary_negative_em_candidate_verified'])
 def test_09_graph_context_not_homology(self):
  rows=read('sources/context_path_witnesses.json');self.assertEqual(len(rows),484)
  self.assertEqual({r['contour'] for r in rows},{'group_primary','group_conservative_ig'})
  for r in rows:
   path=json.loads(r['context_path_to_development']);self.assertEqual(path[0],r['node_id']);self.assertTrue(path[-1].startswith('C-'));self.assertEqual(r['provenance_transferred'],'false')
  overlap=read('sources/joint_overlap_audit.json')
  for r in overlap:self.assertEqual(r['known_context_overlap'],'true');self.assertEqual(r['assayed_graph_complete'],'false');self.assertEqual(r['no_overlap_certified'],'false')
 def test_10_compilation_reference_is_explicit_not_sequence_only(self):
  source=read('sources/compilation_source_context.json')[0]['content'];comp=next(r for r in source if r['source_id']=='pmid:16537487')
  self.assertIn('pmid:14691246',comp['linked_references']);self.assertEqual(comp['source_role'],'compilation')
  for r in read('proposed_passport_updates.json'):
   if r['primary_table_sequence_match_verified']:self.assertIn('reference14',r['primary_match_basis'])
 def test_11_SI_and_protocol_limits(self):
  for r in read('si_scope_audit.json'):self.assertFalse(r['files_read']);self.assertFalse(r['negative_assay_evidence'])
  p=read('protocol_reference_audit.json');self.assertFalse(p['row_transfer']);self.assertEqual(p['reference_protocol']['concentrations_uM'],[50,200,500,1000]);self.assertEqual(p['current_negative_window'],'1 month')
 def test_12_totals_no_training(self):
  s=read('summary.json');self.assertEqual(s['matched_primary_cells'],53);self.assertEqual(s['matched_negative_cells'],53);self.assertEqual(s['matched_positive_cells'],0)
  self.assertEqual(s['matched_cell_chemistry_counts'],{'both_free':33,'both_protected':15,'unresolved_footnote_scope':5})
  self.assertEqual((s['cohort_experiments'],s['positive'],s['conditional_negative']),(30,25,5))
  self.assertFalse(any(s[k] for k in ['training_ready','model_fit_performed','decisions_applied','new_admissions','new_independent_groups','prior_packages_modified','stage_complete']))
  old=json.loads((P/'data/reviews/013/step6_helix8520484/summary.json').read_text())
  self.assertEqual(s['all_seven_steps_records'],old['all_six_steps_records']+242);self.assertEqual(s['all_seven_steps_defer'],old['all_six_steps_defer']+242)
  old_ids=[]
  for directory in ['step1_amylome','step2_ache','step3_galectin7','step4_myoc','step5_waltz','step6_helix8520484']:
   old_ids.extend(r['record_id'] for r in json.loads((P/'data/reviews/013'/directory/'proposed_passport_updates.json').read_text()))
  current_ids=[r['record_id'] for r in read('proposed_passport_updates.json')]
  self.assertEqual(len(old_ids),178);self.assertEqual(len(set(old_ids+current_ids)),420)
 def test_13_reproducibility(self):
  with tempfile.TemporaryDirectory() as t:
   m.build(Path(t))
   for n in m.GENERATED:self.assertEqual((D/n).read_bytes(),(Path(t)/n).read_bytes(),n)
if __name__=='__main__':unittest.main(verbosity=2)
