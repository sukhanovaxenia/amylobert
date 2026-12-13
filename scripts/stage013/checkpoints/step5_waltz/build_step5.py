"""Build row-level WALTZ evidence audit; do not infer experimental outcomes from scores."""
from pathlib import Path
import argparse,json,csv,collections
D=Path(__file__).resolve().parents[4]/'data/reviews/013/step5_waltz'
GENERATED=['proposed_passport_updates.json','proposed_passport_updates.tsv','sequence_checklist.json','sequence_checklist.tsv','dataset_membership_audit.json','dataset_membership_audit.tsv','summary.json','five_task_summary.json','five_task_summary.tsv','REPORT.md','SUMMARY_013_PRIORITY1.md']
def read(n):return json.loads((D/n).read_text())
def training_rows():
 rows=[];section=None
 for i,line in enumerate((D/'sources/trainingset.txt').read_text().splitlines(),1):
  if line.strip() in ['Waltz_Set1','AmylHex']:section=line.strip();continue
  if line.strip():
   cells=line.split('\t');rows.append(dict(source_section=section,line_number=i,sequence=cells[0],label_raw=cells[1] if len(cells)>1 else '',label_interpretation='plus_marker' if len(cells)>1 and cells[1]=='+' else 'blank_marker_not_morphology',used_for_provenance=False))
 return rows
def build(out):
 out=Path(out);out.mkdir(parents=True,exist_ok=True)
 def dump(n,x):(out/n).write_text(json.dumps(x,ensure_ascii=False,sort_keys=True,indent=2,allow_nan=False)+'\n')
 def emit(n,rows):
  dump(n+'.json',rows)
  with (out/(n+'.tsv')).open('w',newline='') as f:
   w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)),delimiter='\t',lineterminator='\n');w.writeheader()
   for r in rows:w.writerow({k:'' if v is None else json.dumps(v,ensure_ascii=False) if isinstance(v,(list,dict,bool)) else v for k,v in r.items()})
 prior=read('sources/prior-passports.json');tr=training_rows();emit('dataset_membership_audit',tr)
 idx=collections.defaultdict(list)
 for r in tr:idx[r['sequence']].append(r)
 add=read('sources/addendum-experimental-rows.json');neg={r['experimental_sequence']:r for r in add if r['section']=='Negatives'}
 table2={r['sequence'] for r in read('sources/si-table2-rows.json')}
 witnesses=collections.defaultdict(dict)
 for w in read('sources/context-path-witnesses.json'):
  witnesses[w['node_id'].split(':',1)[1]][w['contour']]=dict(path=json.loads(w['context_path_to_development']),edge_reasons=json.loads(w['edge_reasons']))
 updates=[]
 for old in sorted(prior,key=lambda r:r['record_id']):
  seq=old['sequence'];hits=idx[seq];n=neg.get(seq);w=witnesses[old['record_id']]
  if n:
   bucket='sup35_decapeptide_author_reported_nonfibrillar';locator=f"Addendum Table1 Negatives; Sup35 {n['start']}–{n['end']}"
   needs=['original morphology method/result linked to this decapeptide','same-arm incubation age and conditions','N/C chemistry and effective sequence']
  elif hits:
   bucket='waltz_set1_training_membership_morphology_unresolved';locator='author trainingset.txt Waltz_Set1, lines '+','.join(str(r['line_number']) for r in hits)
   needs=['row-resolved original experimental series versus literature attribution','meaning of blank label and direct negative EM distinguishing no aggregates from amorphous beta aggregates','same-arm incubation age and conditions','N/C chemistry and effective sequence']
  else:
   bucket='DFQKQQ_isolated_hexapeptide_unresolved';locator='absent from author training blocks and Addendum experimental-peptide column'
   needs=['primary experiment on isolated DFQKQQ, not a longer containing peptide','direct negative morphology','same-arm incubation age and conditions','N/C chemistry and effective sequence']
  updates.append(dict(record_id=old['record_id'],source_db=old['source_db'],source_identifier='pmid:20154676',sequence=seq,sequence_length=len(seq),review_bucket=bucket,
   branch_id='pmid:20154676|'+old['source_db']+'|'+bucket,branch_status='evidence_partition_not_certified_assay',
   source_publication_link_preexisting=True,source_row_locator=locator,source_row_presence_verified=bool(hits or n),source_row_and_label_verified=bool(n),
   source_provenance_kind='primary_Sup35_screen_author_assertion' if n else 'training_source_block; original assay provenance unresolved' if hits else 'isolated-peptide source not verified',
   training_memberships=hits,experimental_decapeptide_start=n['start'] if n else None,experimental_decapeptide_end=n['end'] if n else None,benchmark_minus5_footnote=bool(n and n['footnote_b']),
   negative_fibril_author_claim_verified=bool(n),negative_direct_endpoint_verified=False,
   negative_endpoint_evidence='authors explicitly report no fibers under unified conditions; row is under Negatives' if n else 'catalogue negative plus training blank cell; morphology undefined' if hits else 'catalogue negative only; primary isolated-hexapeptide endpoint unresolved',
   no_aggregation_verified=False,amorphous_beta_aggregate_verified=False,morphology_class='nonfiber_author_claim_without_row_method' if n else 'unresolved',
   same_arm_morphological_window=None,arm_window_verified=False,observation_window=None,n_terminus=None,c_terminus=None,seq_effective=None,modifications=None,purity=None,
   assayed_material_verified=False,concentration_value=None,concentration_unit=None,pH=None,temperature=None,buffer_salts=None,agitation=None,seeding=None,
   conditions_status='not_verified_for_target_arm; no SI_Table2 or later_WALTZ_DB transfer',conditions_without_imputation=True,SI_Table2_member=seq in table2,
   known_context_overlap=True,context_path_witnesses=w,group_primary=old['old_group_context']['group_primary'],group_conservative_ig=old['old_group_context']['group_conservative_ig'],
   graph_status='frozen012_cycle2 context witnesses; not recomputed and not evidence for biological homology or shared assay',new_independent_group_count=0,
   missing_for_admission=needs,proposed_decision='DEFER_incomplete_branch_evidence',pilot_admissible=False,decision_applied=False,label_changed=False,
   provenance_transferred_from_graph_or_sequence=False))
 emit('proposed_passport_updates',updates)
 checklist=[]
 for seq in sorted({r['sequence'] for r in updates}):
  rows=[r for r in updates if r['sequence']==seq];x=rows[0]
  checklist.append(dict(sequence=seq,record_ids=[r['record_id'] for r in rows],record_count=len(rows),source_dbs=sorted({r['source_db'] for r in rows}),review_bucket=x['review_bucket'],source_row_locator=x['source_row_locator'],negative_author_claim=x['negative_fibril_author_claim_verified'],negative_direct_endpoint_verified=False,arm_window_verified=False,chemical_form_verified=False,decision='DEFER',missing_for_admission=x['missing_for_admission']))
 emit('sequence_checklist',checklist)
 counts=collections.Counter(r['review_bucket'] for r in updates)
 s=dict(stage='013',checkpoint='step5_waltz',records_reviewed=len(updates),unique_sequences=len(checklist),record_buckets=dict(counts),paired_catalogue_sequences=sum(r['record_count']==2 for r in checklist),
  training_set1_target_sequences=sum(r['review_bucket'].startswith('waltz_set1') for r in checklist),Sup35_negative_claims_verified=31,isolated_DFQKQQ_unresolved=1,
  target_sequences_in_AmylHex=0,target_sequences_in_SI_Table2=0,target_negative_morphology_verified=0,target_no_aggregation_verified=0,target_amorphous_class_verified=0,target_windows_verified=0,target_terminal_chemistry_verified=0,
  context_paths_verified=len(read('sources/context-path-witnesses.json')),proposed_defer=len(updates),new_admissions=0,new_independent_groups=0,
  cohort_experiments=30,positive=25,conditional_negative=5,training_ready=False,model_fit_performed=False,prior_packages_modified=False,stage_complete=False,
  priority1_review_pass_completed=True,all_priority1_evidence_gaps_resolved=False,main_article_full_text_read=False,supplement_read=True,supplement_Table1_complete=False)
 dump('summary.json',s)
 tasks=[dict(step=1,pmid='20133726',records=8,unique_sequences=4,outcome='DEFER8; TableS2/Results negative morphology and windows proposed verified; terminal chemistry unresolved',proposed_defer=8,proposed_exclusions=0,new_admissions=0),dict(step=2,pmid='18350169',records=2,unique_sequences=2,outcome='positive EM E2/A andK14/A; propose exclusion from negative queue, not applied',proposed_defer=0,proposed_exclusions=2,new_admissions=0),dict(step=3,pmid='25172508',records=5,unique_sequences=5,outcome='DEFER5; no direct negative morphology with linked window; F33-Q67 chemistry unresolved',proposed_defer=5,proposed_exclusions=0,new_admissions=0),dict(step=4,pmid='24333014',records=1,unique_sequences=1,outcome='DEFER accepted by user; negative AFM verified; sample age and terminal chemistry unresolved; existing MYOC',proposed_defer=1,proposed_exclusions=0,new_admissions=0),dict(step=5,pmid='20154676',records=150,unique_sequences=91,outcome='DEFER150; 118 training-block rows,31 Sup35 author claims,1 isolated hexapeptide unresolved; target EM/chemistry/windows not verified',proposed_defer=150,proposed_exclusions=0,new_admissions=0)]
 emit('five_task_summary',tasks)
 for target,source in [('REPORT.md','report_source.md'),('SUMMARY_013_PRIORITY1.md','five_task_report_source.md')]:
  (out/target).write_text((D/source).read_text())
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--out',type=Path,required=True);build(a.parse_args().out)
