"""Reproducible tau source audit; preserve original sequences and decisions."""
from pathlib import Path
import argparse,csv,json
D=Path(__file__).resolve().parents[4]/'data/reviews/013/step8_tau10805776'
GENERATED=['table1_transcription.json','record_audit.tsv','proposed_passport_updates.json','sequence_conflict.json','method_window_audit.json','graph_context_audit.tsv','summary.json','REPORT_STEP8.md']
# Visual transcription of original PMC Table1 JPEG, including ellipses and raw signs.
TABLE=[
 ('K19','Q244...PGGGKVQIVYKPV...N368','+',None),
 ('K19-Mut. deltaVQI','Q244...PGGGK---VYKPV...N368','-','CPAD_1630'),
 ('K19-Mut. NAE','Q244...PGGGKNAEVYKPV...N368','-','CPAD_1742'),
 ('K19-Mut. Y310E','Q244...PGGGKVQIVEKPV...N368','-','CPAD_1743'),
 ('K19/Chym.','QTAPVPMPDLKNVKSKIGSTENLKHQPGGGKVQIVY','-','CPAD_1978'),
 ('K19/Chym.','KPVDLSKVTSKCGSLGNIHHKPGGGQVEVKSEKLDF','-','CPAD_1977'),
 ('K19/Chym.','KDRVQSKIGSLDNITHVPGGGN','-','CPAD_1905'),
 ('K19/GluC pH4.0','QTAPVPMPDLKNVKSKIGSTE','-','CPAD_1892'),
 ('K19/GluC pH4.0','NLKHQPGGGKVQIVYKPVDLSKVTSKCGSLGNIHHKPGGGQVE','+',None),
 ('K19/GluC pH4.0','VKSE','-','CPAD_6'),
 ('K19/GluC pH4.0','KLDFKDRVQSKIGSLDNITHVPGGGN','-','CPAD_1937'),
 ('K19/GluC pH7.8','QTAPVPMPD','-','CPAD_1548'),
 ('K19/GluC pH7.8','LKNVKSKIGSTE','-','CPAD_1717'),
 ('K19/GluC pH7.8','NLKHQPGGGKVQIVYKPVD','*',None),
 ('K19/GluC pH7.8','LSKVTSKCGSLGNIHHKPGGGQVE','-','CPAD_1922'),
 ('K19/GluC pH7.8','VKSEKLDFKDRVQSKIGSLDNITHVPGGGN','-','CPAD_1959'),
 ('PHF8','GKVQIVYK','*',None),('PHF6','VQIVYK','*',None),
 ('V313-K321','VDLSKVTSK','-','CPAD_1551'),
 ('V318-G335','VTSKCGSLGNIHHKPGGG','-','CPAD_1855'),
 ('G335-E342','GQVEVSKE','-','CPAD_1505')]
MUTANTS={'CPAD_1630':'K19_deltaVQI','CPAD_1742':'K19_NAE','CPAD_1743':'K19_Y310E'}
CD={'CPAD_1505':'GQVEVKSE','CPAD_1551':'VDLSKVTSK','CPAD_1855':'VTSKCGSLGNIHHKPGGG'}
def load(n):return json.loads((D/n).read_text())
def dump(o,n,v):(o/n).write_text(json.dumps(v,ensure_ascii=False,sort_keys=True,indent=2,allow_nan=False)+'\n')
def tsv(o,n,rows,fields):
 with (o/n).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader()
  for r in rows:w.writerow({k:'NULL' if r.get(k) is None else str(r[k]).lower() if isinstance(r[k],bool) else json.dumps(r[k],ensure_ascii=False,sort_keys=True) if isinstance(r[k],(list,dict)) else r[k] for k in fields})
def build(o):
 o.mkdir(parents=True,exist_ok=True)
 table=[dict(row_number=i,sample_label=label,sequence_display=seq,aggregation_sign_raw=sign,catalogue_candidate=rid,
  sequence_display_is_complete_peptide='...' not in seq,
  minus_is_direct_EM_assignment=False,window=None,source='sources/pq09040290t1.jpg',
  sign_note='Raw Aggr. symbol; no row-specific EM method/window given; asterisk retained without inventing a legend' if sign=='*' else 'Table1 aggregation status; method/window not specified per row')
  for i,(label,seq,sign,rid) in enumerate(TABLE,1)]
 dump(o,'table1_transcription.json',table);index={r['catalogue_candidate']:r for r in table if r['catalogue_candidate']}
 records=[]
 for prior in sorted(load('sources/prior-passports.json'),key=lambda r:int(r['record_id'].split('_')[1])):
  r=dict(prior);rid=r['record_id'];t=index[rid];mut=rid in MUTANTS;conflict=rid=='CPAD_1505';cd=rid in CD
  category='long_construct_excerpt_not_assayed_short_peptide' if mut else 'internal_source_sequence_conflict' if conflict else 'CD_peptide_with_Table1_negative' if cd else 'proteolytic_peptide_with_Table1_negative'
  reasons=['negative_morphology_not_linked_to_this_material','same_arm_negative_window_unverified','termini_and_effective_chemistry_unresolved']
  if mut:reasons.insert(0,'catalogue_short_chain_is_excerpt_of_K19_mutant_not_full_assayed_construct')
  if conflict:reasons.insert(0,'Table1_GQVEVSKE_vs_Fig5E_GQVEVKSE_internal_source_conflict')
  r.update(proposed_decision='DEFER',decision_applied=False,label_changed=False,pilot_admissible=False,sequence_changed=False,
   source_access_status='full_HTML_and_Table1_Fig1_Fig3_Fig5_Fig7_images_read',full_text_read=True,
   source_row_locator=f'Table1 row{t["row_number"]} ({t["sample_label"]})'+('; Fig1G and Results(vi)/Fig7B' if mut else '; Fig5E' if cd else ''),
   source_row_status=category,source_table_sequence=t['sequence_display'],table1_sample_label=t['sample_label'],table1_aggregation_sign=t['aggregation_sign_raw'],
   source_table_sequence_exact=not mut,assayed_sequence_verified=not mut and not conflict,assayed_material_verified=False,
   source_row_and_label_verified=not mut and not conflict,source_row_and_label_scope='Table1 aggregation-minus only; not a direct negative morphology passport',
   assayed_material='recombinant K19 mutant; catalogue shows local segment only' if mut else 'peptide G335-E342; primary article disagrees on exact chain' if conflict else 'peptide represented by full chain in Table1; termini/redox state not fully specified',
   branch_id=f'pmid:10805776|Table1|row{t["row_number"]}',branch_id_status='source_table_row_not_completed_experimental_passport',
   source_construct_context=MUTANTS.get(rid),source_construct_negative_EM_verified=mut,source_construct_negative_EM_window='24 h' if mut else None,
   source_construct_EM_evidence='Results(vi) explicitly states no fibers by EM (not shown) for K19 mutants after24h; not evidence for isolated displayed short segment' if mut else None,
   negative_endpoint='Table1 aggregation-minus; no material-specific negative EM/window verified for catalogue peptide',negative_direct_endpoint_verified=False,arm_window_verified=False,
   observation_window=None,seq_effective=None,n_terminus=None,c_terminus=None,modifications=None,pH=None,temperature=None,concentration_value=None,concentration_unit=None,buffer_salts=None,agitation=None,seeding=None,
   conditions_status='Only method/material contexts stored separately; no assignment of generic assembly conditions',conditions_without_imputation=True,
   preparation_context=(dict(method='chymotrypsin digestion of K19',duration='30 min',temperature='room temperature',buffer='50mM NH4CO3',pH=8.4) if 'Chym' in t['sample_label'] else dict(method='GluC digestion of K19',duration='overnight',temperature='room temperature',buffer='50mM NH4Ac' if '4.0' in t['sample_label'] else '50mM NaHPO4',pH=4.0 if '4.0' in t['sample_label'] else 7.8) if 'GluC' in t['sample_label'] else None),
   cd_context=dict(source='Fig5E caption and Results(iv)',source_sequence=CD[rid],concentration_value=50,concentration_unit='uM',buffer='10mM NH4 acetate',temperature='room temperature',pH=None,heparin_uM=[0,50],TFE_for_E_verified=False,observation_window=None,is_direct_negative_morphology=False,applies_to_catalogue_chain=not conflict) if cd else None,
   chemical_caveat='Cys322 monomer/dimer states depend on DTT/oxidation in article; no assumed disulfide state for isolated catalogue chain; terminal caps not established',
   verification_status='Table1_and_Fig5_reviewed_DEFER_retained',blocking_reasons=reasons,
   proposed_sequence_correction=None,catalogue_error_proven=False,
   group_independence_checked='32 frozen012_cycle2 context rows checked; no new assayed graph',known_context_overlap=True,no_overlap_in_both_contours_verified=False,new_independent_group_count=0,
   provenance_transferred_from_graph_or_sequence=False)
  records.append(r)
 dump(o,'proposed_passport_updates.json',records)
 tsv(o,'record_audit.tsv',records,['record_id','sequence','sequence_length','table1_sample_label','source_table_sequence','table1_aggregation_sign','source_row_status','source_table_sequence_exact','assayed_sequence_verified','source_construct_context','source_construct_negative_EM_verified','source_construct_negative_EM_window','negative_direct_endpoint_verified','observation_window','proposed_decision','decision_applied','blocking_reasons'])
 conflict=dict(record_id='CPAD_1505',catalogue='GQVEVSKE',Table1_image='GQVEVSKE',Fig5E_caption='GQVEVKSE',source_residue_interval='335-342 in htau40 numbering',difference='positions6/7 S,K versus K,S',
  corroborating_context=['Fig1 PHF47 ends GQVEVKSE','Table1 separate VKSE fragment','Table1 long chymotryptic fragment contains GQVEVKSE','Discussion refers to337VEVKSE342'],
  conclusion='internal_primary_source_sequence_inconsistency; Table1 agrees with catalogue; cannot establish assayed tube identity or prove catalogue-only error',
  preferred_native_context_sequence='GQVEVKSE',preferred_context_is_material_verification=False,sequence_correction_applied=False,proposed_sequence_correction=None,
  required_resolution='author correction/erratum or original synthesis, sequencing or mass data identifying G335-E342 sample; native parent string alone cannot establish assayed reagent')
 dump(o,'sequence_conflict.json',conflict)
 methods=[
  dict(locator='Table1',material='proteolytic peptides and K19 constructs',endpoint='Aggr. signs, methods not specified per row',window=None,transfer_to_catalogue_negative_EM=False),
  dict(locator='Fig5E',material='VDLSKVTSK; VTSKCGSLGNIHHKPGGG; GQVEVKSE in caption',endpoint='CD response +/-heparin',window=None,transfer_to_catalogue_negative_EM=False),
  dict(locator='Methods PHF Assembly',material='generic tau constructs/fragments',endpoint='ThS OR EM OR sedimentation',window='minutes to several days',temperature_C=37,concentrations='typically1-100uM',buffers='50mM NH4Ac pH7 OR20mM Mops-NaOH pH7',transfer_to_catalogue_negative_EM=False),
  dict(locator='Methods Generation of Proteolytic Fragments',material='K19 digestion',endpoint='material preparation',window='trypsin2h; chymotrypsin30min; GluC overnight',transfer_to_catalogue_negative_EM=False),
  dict(locator='Methods Spot Membrane-Binding Assay / Fig4',material='immobilized15mers with125I-PHF43 probe',endpoint='binding under nonpolymerizing conditions',window='2h membrane incubation; overnight autoradiography',transfer_to_catalogue_negative_EM=False),
  dict(locator='Methods Electron Microscopy',material='grid preparation',endpoint='technical preparation',window='1min grid adsorption;45sec stain',concentration='diluted1-10uM for grids, not assembly',transfer_to_catalogue_negative_EM=False),
  dict(locator='Fig7A',material='PHF47 Pro mutants',endpoint='ThS',window='24h',transfer_to_catalogue_negative_EM=False),
  dict(locator='Results(vi)/Fig7B',material='K19_deltaVQI/K19_NAE/K19_Y310E whole constructs',endpoint='no fibers byEM explicitly stated, not shown; sedimentation figure',window='24h',negative_morphology_for_named_construct=True,transfer_to_catalogue_negative_EM=False),
  dict(locator='Fig7C',material='htau23 mutants',endpoint='sedimentation; complete loss ofPHF formation stated',window='3days',transfer_to_catalogue_negative_EM=False),
  dict(locator='Fig3E/F',material='PHF8/PHF6',endpoint='positive filament micrographs',window=None,concentration='660uM peptide and660uM heparin',transfer_to_catalogue_negative_EM=False),
  dict(locator='Fig2/3A-D',material='htau23/PHF43 and seeds',endpoint='positive assembly controls',window='kinetic half-times are not negative windows',transfer_to_catalogue_negative_EM=False)]
 dump(o,'method_window_audit.json',methods)
 paths=load('sources/context_path_witnesses.json');tsv(o,'graph_context_audit.tsv',paths,list(paths[0]))
 b=load('baseline.json');summary=dict(records_reviewed=16,unique_sequences=16,table1_rows_transcribed=21,exact_full_chain_Table1_matches=13,
  proteolytic_full_chain_matches=10,Fig5E_Table1_peptides=3,consistent_Fig5E_peptide_chains=2,internal_source_sequence_conflicts=1,K19_construct_excerpts=3,
  negative_morphology_verified_for_catalogue_peptide=0,negative_window_verified_for_catalogue_peptide=0,proposed_defer=16,proposed_exclusions=0,decisions_applied=False,new_admissions=0,new_independent_groups=0,
  cohort_experiments=30,positive=25,conditional_negative=5,training_ready=False,model_fit_performed=False,prior_packages_modified=False,stage_complete=False,
  all_eight_steps_records=436,all_eight_steps_defer=422,all_eight_steps_proposed_exclusions=14,graph_context_rows=32,
  frozen_review_files=len(b['frozen_review_files_sha256']),frozen_code_config_files=len(b['code_config_sha256']),frozen_release_files=len(b['release_sha256']),next_subject_tail='pmid:16537488',previous_access_limitation='013.7 standalone SI14691246 still not obtained')
 dump(o,'summary.json',summary)
 rows='\n'.join(f"|{r['record_id']}|`{r['sequence']}`|{r['table1_sample_label']}|{r['source_row_status']}|" for r in records)
 report=(D/'REPORT_TEMPLATE.md').read_text().format(rows=rows)
 (o/'REPORT_STEP8.md').write_text(report)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--output',type=Path,required=True);a=ap.parse_args()
 if a.output.resolve()==D:raise SystemExit('Use a new directory, not the frozen checkpoint')
 build(a.output)
