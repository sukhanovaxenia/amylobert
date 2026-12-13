"""Evidence-boundary tests and immutable-input/reproducibility checks for 013.9."""
from pathlib import Path
import ast,collections,csv,hashlib,importlib.util,json,sys,tempfile,unittest
from bs4 import BeautifulSoup
sys.dont_write_bytecode=True
D=Path(__file__).resolve().parents[4]/'data/reviews/013/step9_insulin_b2m16537488'
def read(n):return json.loads((D/n).read_text())
def tab(n):
 with (D/n).open() as f:return list(csv.DictReader(f,delimiter='\t'))
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
b=read('baseline.json');P=Path(b['project_root'])
spec=importlib.util.spec_from_file_location('build_step9',D/'build_step9.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
class Audit(unittest.TestCase):
 def test_01_frozen_reviews_code_release(self):
  self.assertEqual(len(b['frozen_review_files_sha256']),685)
  for rel,h in {**b['frozen_review_files_sha256'],**b['code_config_sha256']}.items():self.assertEqual(sha(P/rel),h,rel)
  for rel,h in b['release_sha256'].items():self.assertEqual(sha(P.parent/'amylodb/data/releases/amylodb-2026.12.03.graph1'/rel),h,rel)
  for p,h in b['additional_readonly_sources_sha256'].items():self.assertEqual(sha(Path(p)),h,p)
  self.assertEqual(sha(D.parent/'finalization/input/README_before013.md'),b['readme_sha256'])
 def test_02_manifest_and_access_boundaries(self):
  names=[]
  for line in (D/'SHA256SUMS').read_text().splitlines():
   h,n=line.split('  ',1);self.assertEqual(sha(D/n),h,n);names.append(n)
  self.assertEqual(set(names),{str(f.relative_to(D)) for f in D.rglob('*') if f.is_file() and f.name!='SHA256SUMS' and '__pycache__' not in f.parts})
  for r in read('source_access_log.json'):
   self.assertEqual(sha(D/r['local_file']),r['sha256'])
   if r['local_file'].endswith('si-index.html'):self.assertFalse(r['used_for_evidence']);self.assertIn('not_SI',r['availability'])
  self.assertTrue((D/'sources/article.pdf').read_bytes().startswith(b'%PDF'))
  meta=read('sources/si_capture_metadata.json');self.assertFalse(meta['raw_SI_HTML_downloaded']);self.assertTrue(meta['blank_cells_preserved'])
 def test_03_population_and_compilation_reference(self):
  rows=read('proposed_passport_updates.json');pairs={(r['record_id'],r['sequence']) for r in rows}
  self.assertEqual(len(rows),242);self.assertEqual(len(pairs),242)
  for name in ['sources/prior-passports.json','sources/step7-proposed-passports.json','sources/release-rows.json']:self.assertEqual(pairs,{(r['record_id'],r['sequence']) for r in read(name)})
  c=collections.Counter(r['sequence'] for r in rows);self.assertEqual(len(c),121);self.assertEqual(set(c.values()),{2})
  for seq in c:self.assertEqual({r['source_db'] for r in rows if r['sequence']==seq},{'CPAD','WALTZ-DB'})
  wb=read('sources/cpad-workbook-rows.json');self.assertEqual(sha(Path(wb['source'])),wb['sha256'])
  for r in wb['rows']:self.assertIn((r['record_id'],r['fields']['Peptide']),pairs);self.assertEqual(str(r['fields']['PMID']),'16537487')
  comp=[r for f in read('sources/compilation_source_context.json') for r in f['content'] if r['source_id']=='pmid:16537487']
  self.assertTrue(comp);self.assertIn('pmid:16537488',comp[0]['linked_references'])
 def test_04_SI_captures_roundtrip_and_identifiers(self):
  two=read('primary_si_table2.json');three=read('primary_si_table3.json');self.assertEqual(len(two),60);self.assertEqual(len(three),60)
  self.assertEqual({r['sequence'] for r in two},{r['sequence'] for r in three})
  for r in two:self.assertEqual((D/'sources/si-table2-capture.txt').read_text().splitlines()[r['table2_row']-1].split('|')[r['table2_col']-1],r['source_label_raw'])
  keys=['source_label_raw','precipitate_40d_raw','CR_raw','ThT_raw','screened_grids_raw','ppt_morphology_raw','fibrils_raw','crystals_raw']
  self.assertEqual('\n'.join('|'.join(r[k] for k in keys) for r in three)+'\n',(D/'sources/si-table3-capture.txt').read_text())
  self.assertEqual(collections.Counter(len(r['sequence']) for r in three),{6:59,5:1})
  self.assertEqual(collections.Counter(r['family'] for r in three),{'INS':17,'B2M':43})
  r=next(r for r in three if r['sequence']=='FVNQHL');self.assertEqual(r['table2_label'],'IB1:FVNQHL');self.assertEqual(r['source_label_raw'],'IB:FVNQHL');self.assertTrue(r['source_label_discrepancy'])
 def test_05_crosswalk_50_of73_not_duplicate(self):
  cross=tab('sequence_crosswalk.tsv');old={r['sequence'] for r in cross if r['matched_14691246_Table1']=='true'};new={r['sequence'] for r in cross if r['matched_16537488_SI']=='true'}
  self.assertEqual((len(old),len(new),len(old|new)),(48,50,98));self.assertFalse(old&new)
  self.assertEqual(len(cross)-len(old|new),23)
  rows=[r for r in read('proposed_passport_updates.json') if r['step9_primary_SI_candidate_verified']];self.assertEqual(len(rows),100)
  self.assertEqual(collections.Counter(r['family_context'] for r in rows),{'INS':26,'B2M':74})
  self.assertFalse({'GIVEQ','LSFSKD'}&{r['sequence'] for r in rows})
 def test_06_Table1_independent_main_text_check(self):
  soup=BeautifulSoup((D/'sources/article.html').read_text(),'html.parser');table=soup.select_one('table');raw=[]
  for tr in table.select('tr'):
   cells=[c.get_text(' ',strip=True) for c in tr.find_all(['td','th'],recursive=False)]
   if cells and ':' in cells[0]:raw.append(cells)
  self.assertEqual(len(raw),18)
  blank={r[0].split(':')[-1].strip() for r in raw if not r[1]}
  queued={r['sequence'] for r in read('proposed_passport_updates.json')}
  self.assertEqual(len(blank),10);self.assertEqual(blank&queued,{'FVNQHL','GSHLVE','HLVEAL','KVEHSD','SDLSFS','SHLVEA','SLYQLE','YQLENY','YVSGFH'})
  positive={r[0].split(':')[-1].strip() for r in raw if r[1]}
  self.assertEqual(positive,{'LYQLEN','LVEALY','VEALYL','KDWSFY','FYLLYY','LLYYTE','NHVTLS','KIVKWD'})
  si={r['sequence']:r for r in read('primary_si_table3.json')}
  self.assertEqual({s for s,r in si.items() if r['fibrils_raw'] or r['crystals_raw']},positive)
 def test_07_morphology_not_blank_imputation(self):
  rr=[r['step9_candidate_evidence']['si_row'] for r in read('proposed_passport_updates.json') if r['step9_primary_SI_candidate_verified']]
  unique={r['sequence']:r for r in rr};ambiguous={s for s,r in unique.items() if 'Ribbons and fibrils' in r['ppt_morphology_raw']}
  self.assertEqual(ambiguous,{'HLVEAL','IQRTPK','DIEVDL'})
  self.assertEqual(sum(r['ppt_morphology_raw']=='-' for r in unique.values()),6)
  for r in rr:self.assertEqual(r['fibrils_raw'],'');self.assertEqual(r['crystals_raw'],'');self.assertFalse(r['negative_direct_endpoint_verified']);self.assertFalse(r['blank_cells_are_explicit_negatives'])
  for s in ambiguous:self.assertIn('ambiguous',unique[s]['morphology_interpretation'])
  self.assertEqual({s for s,r in unique.items() if r['ThT_raw']=='+'},{'WSFYLL','YYTEFT'})
 def test_08_grid_counts_are_not_outcomes_or_replicates(self):
  rows=read('primary_si_table3.json')
  self.assertEqual(max(r['screened_grid_count'] for r in rows),4)
  for r in rows:self.assertEqual(r['screened_grid_count'],r['screened_grids_raw'].count('√'));self.assertGreaterEqual(r['screened_grid_count'],1)
  for r in read('proposed_passport_updates.json'):
   if r['step9_primary_SI_candidate_verified']:self.assertFalse(r['step9_candidate_evidence']['polymerization_context']['aliquots_prove_independent_biological_replicates'])
 def test_09_windows_and_chemistry_not_transferred(self):
  meta=read('sources/si_capture_metadata.json');self.assertEqual(meta['header_groups']['Ppt after 40 days incubation'],'standalone rowspan=2 column');self.assertNotIn('40',str(meta['header_groups']['EM']))
  for r in read('method_window_audit.json'):self.assertFalse(r['transfer_to_negative_EM_window'])
  for r in read('proposed_passport_updates.json'):
   self.assertIsNone(r['observation_window']);self.assertIsNone(r['seq_effective']);self.assertFalse(r['arm_window_verified'])
   for k in ['n_terminus','c_terminus','pH','concentration_value','temperature']:self.assertIsNone(r[k])
   if r['step9_primary_SI_candidate_verified']:
    c=r['step9_candidate_evidence']['polymerization_context'];self.assertEqual((c['concentration_value'],c['concentration_unit'],c['pH'],c['temperature_C']),(2,'mM',2.5,37))
    self.assertIsNone(c['seeding']);self.assertIsNone(c['n_terminus']);self.assertIsNone(c['c_terminus']);self.assertIsNone(c['em_sample_age'])
 def test_10_prior48_evidence_retained(self):
  before={r['record_id']:r for r in read('sources/step7-proposed-passports.json')}
  n=0
  for r in read('proposed_passport_updates.json'):
   if not r['step9_primary_SI_candidate_verified']:
    self.assertEqual({k:v for k,v in r.items() if not k.startswith('step9_')},before[r['record_id']])
    n+=bool(r['primary_table_sequence_match_verified'])
  self.assertEqual(n,96)
 def test_11_graph_is_context_not_provenance(self):
  g=tab('graph_context_audit.tsv');self.assertEqual(len(g),484);self.assertEqual(sum(r['primary_SI_matched']=='true' for r in g),200)
  self.assertEqual(collections.Counter(r['contour'] for r in g),{'group_primary':242,'group_conservative_ig':242})
  for r in g:
   self.assertTrue(json.loads(r['path'])[-1].startswith('C-'))
   for k in ['independence_certified','provenance_transferred','alignment_edge_created']:self.assertEqual(r[k],'false')
 def test_12_decisions_no_relabelling_or_admission(self):
  for r in read('proposed_passport_updates.json'):
   self.assertEqual(r['decision'],'DEFER');self.assertEqual(r['proposed_decision'],'DEFER')
   for k in ['decision_applied','label_changed','pilot_admissible','no_overlap_in_both_contours_verified','provenance_transferred_from_graph_or_sequence','negative_direct_endpoint_verified']:self.assertFalse(r[k])
 def test_13_unique_stage_totals_not_review_events(self):
  r=tab('stage013_latest_record_status.tsv');self.assertEqual(len(r),436);self.assertEqual(len({x['record_id'] for x in r}),436)
  self.assertEqual(sum(x['proposed_decision'].startswith('EXCLUDE_') for x in r),14)
  self.assertEqual(sum(x['proposed_decision'].startswith('DEFER') for x in r),422)
  self.assertTrue(all(x['decision_applied']=='false' and x['pilot_admissible']=='false' for x in r))
  inv=tab('stage013_checkpoint_inventory.tsv');self.assertEqual(len(inv),9);self.assertEqual(sum(int(x['record_review_events']) for x in inv),678);self.assertEqual(int(inv[-1]['new_unique_records']),0)
  for step in read('sources/previous-eight-checkpoints.json'):self.assertEqual(sha(P/step['relative_path']),step['sha256'])
 def test_14_no_training_and_completion_scope(self):
  s=read('summary.json');self.assertEqual((s['cohort_experiments'],s['positive'],s['conditional_negative']),(30,25,5))
  for k in ['training_ready','model_fit_performed','decisions_applied','new_admissions','new_independent_groups','prior_packages_modified','stage013_evidence_complete']:self.assertFalse(s[k])
  self.assertTrue(s['stage013_review_pass_complete']);self.assertEqual(s['stage012_records_not_targeted_in013'],137)
  tree=ast.parse((D/'build_step9.py').read_text())
  for n in ast.walk(tree):
   if isinstance(n,ast.Call):self.assertNotIn(getattr(n.func,'attr',getattr(n.func,'id','')),{'fit','fit_transform','partial_fit','predict','predict_proba'})
 def test_15_reproducibility(self):
  with tempfile.TemporaryDirectory() as t:
   m.build(Path(t))
   for n in m.GENERATED:self.assertEqual((D/n).read_bytes(),(Path(t)/n).read_bytes(),n)
if __name__=='__main__':unittest.main(verbosity=2)
