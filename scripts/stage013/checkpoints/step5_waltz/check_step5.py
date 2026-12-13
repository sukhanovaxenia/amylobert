"""Self-check of WALTZ row provenance, prohibited transfers and frozen inputs."""
from pathlib import Path
import hashlib,json,tempfile,importlib.util,sys,unittest,collections,re
from html.parser import HTMLParser
sys.dont_write_bytecode=True
D=Path(__file__).resolve().parents[4]/'data/reviews/013/step5_waltz'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def read(n):return json.loads((D/n).read_text())
b=read('baseline.json');P=Path(b['project_root'])
spec=importlib.util.spec_from_file_location('build_step5',D/'build_step5.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
class TableParser(HTMLParser):
 def __init__(self):super().__init__();self.inside=False;self.rows=[];self.row=[];self.cell=None
 def handle_starttag(self,tag,attrs):
  if tag=='table':self.inside=True
  if self.inside and tag=='tr':self.row=[]
  if self.inside and tag in ['td','th']:self.cell=[]
 def handle_data(self,data):
  if self.cell is not None:self.cell.append(data)
 def handle_endtag(self,tag):
  if tag in ['td','th'] and self.cell is not None:self.row.append(''.join(self.cell).strip());self.cell=None
  if tag=='tr' and self.inside:self.rows.append(self.row)
  if tag=='table':self.inside=False
class Audit(unittest.TestCase):
 def test_01_frozen_reviews_code_release(self):
  for rel,h in {**b['frozen_review_files_sha256'],**b['code_config_sha256']}.items():self.assertEqual(sha(P/rel),h,rel)
  for rel,h in b['release_sha256'].items():self.assertEqual(sha(P.parent/'amylodb/data/releases/amylodb-2026.12.03.graph1'/rel),h,rel)
  for path,h in b['additional_readonly_sources_sha256'].items():self.assertEqual(sha(Path(path)),h,path)
  self.assertEqual(sha(D.parent/'finalization/input/README_before013.md'),b['readme_sha256'])
 def test_02_manifest(self):
  names=[]
  for line in (D/'SHA256SUMS').read_text().splitlines():
   h,n=line.split('  ',1);self.assertEqual(sha(D/n),h,n);names.append(n)
  self.assertEqual(set(names),{str(f.relative_to(D)) for f in D.rglob('*') if f.is_file() and f.name!='SHA256SUMS' and '__pycache__' not in f.parts})
  self.assertTrue((D/'sources/supplement.pdf').read_bytes().startswith(b'%PDF'))
 def test_03_population(self):
  rows=read('proposed_passport_updates.json');prior=read('sources/prior-passports.json');rel=read('sources/release-rows.json')
  self.assertEqual(len(rows),150);self.assertEqual(len({r['sequence'] for r in rows}),91)
  self.assertEqual({(r['record_id'],r['sequence']) for r in rows},{(r['record_id'],r['sequence']) for r in prior})
  self.assertEqual({(r['record_id'],r['sequence']) for r in rows},{(r['record_id'],r['sequence']) for r in rel})
  self.assertTrue(all(r['is_amyloid']=='False' for r in rel))
  self.assertEqual(collections.Counter(r['source_db'] for r in rows),{'CPAD':91,'WALTZ-DB':59})
  self.assertEqual(collections.Counter(r['sequence_length'] for r in rows),{6:119,10:31})
 def test_04_original_cpad_rows(self):
  rows={r['record_id']:r for r in read('proposed_passport_updates.json')}
  for r in read('sources/cpad-workbook-rows.json')['rows']:
   f=r['fields'];x=rows[r['record_id']]
   self.assertEqual(r['excel_row'],int(r['record_id'].split('_')[1]));self.assertTrue(f['Entry'].startswith('P-'));self.assertEqual(int(f['Entry'].split('-')[1]),r['excel_row']-1)
   self.assertEqual(str(f['PMID']),'20154676');self.assertEqual(f['Classification'],'Non-amyloid');self.assertEqual(f['Peptide'],x['sequence'])
 def test_05_training_membership_not_morphology(self):
  tr=m.training_rows();self.assertEqual(tr,read('dataset_membership_audit.json'))
  a=[r for r in tr if r['source_section']=='Waltz_Set1'];h=[r for r in tr if r['source_section']=='AmylHex']
  self.assertEqual((len(a),len({r['sequence'] for r in a}),len(h)),(120,110,158))
  self.assertEqual(collections.Counter(r['label_raw'] for r in a),{'':71,'+':49});self.assertEqual(collections.Counter(r['label_raw'] for r in h),{'':91,'+':67})
  seqs={r['sequence'] for r in read('proposed_passport_updates.json')}
  self.assertEqual(len(seqs&{r['sequence'] for r in a}),59);self.assertFalse(seqs&{r['sequence'] for r in h})
  self.assertEqual({r['label_raw'] for r in a if r['sequence']=='YAELIV'},{'','+'})
  self.assertEqual({r['sequence'] for r in a}&{r['sequence'] for r in h},{'RGFFYT'})
  for r in read('proposed_passport_updates.json'):
   if r['training_memberships']:
    self.assertTrue(all(x['label_raw']=='' for x in r['training_memberships']))
    self.assertFalse(r['negative_direct_endpoint_verified']);self.assertFalse(r['no_aggregation_verified']);self.assertFalse(r['amorphous_beta_aggregate_verified'])
 def test_06_addendum_experimental_column(self):
  parser=TableParser();parser.feed((D/'sources/addendum-table1.html').read_text());section=None;parsed=[]
  for row in parser.rows:
   if len(row)>2 and row[2] in ['Positives','Negatives']:section=row[2]
   elif row and row[0].isdigit():parsed.append((section,int(row[0]),int(row[1]),row[2][:10]))
  stored=read('sources/addendum-experimental-rows.json')
  self.assertEqual(parsed,[(r['section'],r['start'],r['end'],r['experimental_sequence']) for r in stored])
  negatives={r['experimental_sequence'] for r in stored if r['section']=='Negatives'}
  claims=[r for r in read('proposed_passport_updates.json') if r['negative_fibril_author_claim_verified']]
  self.assertEqual(len(claims),31);self.assertEqual({r['sequence'] for r in claims},negatives)
  self.assertTrue(all(r['source_row_and_label_verified'] and not r['negative_direct_endpoint_verified'] for r in claims))
 def test_07_prediction_footnotes_do_not_relabel(self):
  marked={r['sequence'] for r in read('proposed_passport_updates.json') if r['benchmark_minus5_footnote']}
  self.assertEqual(marked,{'AGYQQQYNPQ','QGGYQQYNPQ','YNPQGGYQQQ','SSSGIKLANA','LANATKKVGT'})
  self.assertTrue(all(not r['label_changed'] and r['negative_fibril_author_claim_verified'] for r in read('proposed_passport_updates.json') if r['sequence'] in marked))
 def test_08_no_substring_transfer(self):
  x=next(r for r in read('proposed_passport_updates.json') if r['sequence']=='DFQKQQ')
  self.assertFalse(x['source_row_presence_verified']);self.assertFalse(x['negative_direct_endpoint_verified']);self.assertFalse(x['label_changed'])
  longer=next(r for r in read('sources/addendum-experimental-rows.json') if r['experimental_sequence']=='NDFQKQQKQA')
  self.assertEqual(longer['section'],'Positives');self.assertNotEqual(x['sequence'],longer['experimental_sequence'])
 def test_09_no_Table2_window_transfer(self):
  t=read('sources/si-table2-rows.json');self.assertEqual(len(t),30);self.assertEqual(len({r['sequence'] for r in t}),29)
  self.assertEqual(collections.Counter(r['fibril_cell_raw'] for r in t),{'+':24,'':6})
  text=(D/'sources/si-page-10.txt').read_text();self.assertTrue(all(r['sequence'] in text for r in t))
  self.assertFalse({r['sequence'] for r in t}&{r['sequence'] for r in read('proposed_passport_updates.json')})
  self.assertTrue(all(not r['SI_Table2_member'] and r['observation_window'] is None for r in read('proposed_passport_updates.json')))
 def test_10_unknowns_and_decisions(self):
  for r in read('proposed_passport_updates.json'):
   for k in ['n_terminus','c_terminus','seq_effective','modifications','purity','pH','temperature','concentration_value','concentration_unit','observation_window','same_arm_morphological_window','buffer_salts','agitation','seeding']:self.assertIsNone(r[k],(r['record_id'],k))
   self.assertTrue(r['proposed_decision'].startswith('DEFER'))
   self.assertFalse(any(r[k] for k in ['negative_direct_endpoint_verified','arm_window_verified','assayed_material_verified','decision_applied','pilot_admissible','provenance_transferred_from_graph_or_sequence']))
 def test_11_both_contours_witnesses(self):
  w=read('sources/context-path-witnesses.json');self.assertEqual(len(w),300)
  for r in read('proposed_passport_updates.json'):
   self.assertEqual(set(r['context_path_witnesses']),{'group_primary','group_conservative_ig'})
   for x in r['context_path_witnesses'].values():
    self.assertTrue(x['path'][0].endswith(':'+r['record_id']));self.assertTrue(x['path'][-1].startswith('C-'));self.assertEqual(len(x['edge_reasons']),len(x['path'])-1)
   self.assertEqual(r['new_independent_group_count'],0)
 def test_12_five_tasks_and_status(self):
  tasks=read('five_task_summary.json');self.assertEqual(sum(r['records'] for r in tasks),166);self.assertEqual(sum(r['proposed_defer'] for r in tasks),164);self.assertEqual(sum(r['proposed_exclusions'] for r in tasks),2)
  prior_summaries=[json.loads((P/'data/reviews/013'/n/'summary.json').read_text()) for n in ['step1_amylome','step2_ache','step3_galectin7','step4_myoc']]
  self.assertEqual([x.get('records_reviewed',x.get('source_records')) for x in prior_summaries],[x['records'] for x in tasks[:4]])
  self.assertEqual(prior_summaries[1]['proposed_negative_queue_exclusions'],2)
  s=read('summary.json');self.assertEqual((s['records_reviewed'],s['unique_sequences'],s['context_paths_verified']),(150,91,300))
  self.assertFalse(any(s[k] for k in ['training_ready','model_fit_performed','new_admissions','new_independent_groups','prior_packages_modified','all_priority1_evidence_gaps_resolved','stage_complete','main_article_full_text_read','supplement_Table1_complete']))
  self.assertEqual((s['cohort_experiments'],s['positive'],s['conditional_negative']),(30,25,5))
 def test_13_reproducibility(self):
  with tempfile.TemporaryDirectory() as t:
   m.build(Path(t))
   for n in m.GENERATED:self.assertEqual((D/n).read_bytes(),(Path(t)/n).read_bytes(),n)
if __name__=='__main__':unittest.main(verbosity=2)
