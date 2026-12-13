"""Self-check of provenance, non-transfer, reproducibility and frozen predecessors."""
from pathlib import Path
import hashlib,json,tempfile,importlib.util,sys
sys.dont_write_bytecode=True
D=Path(__file__).resolve().parents[4]/'data/reviews/013/step3_galectin7'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
r=lambda n:json.loads((D/n).read_text())
b=r('baseline.json');p=Path(b['project_root'])
for rel,h in {**b['frozen_review_files_sha256'],**b['code_config_sha256']}.items():assert sha(p/rel)==h,rel
for rel,h in b['release_sha256'].items():assert sha(p.parent/'amylodb/data/releases/amylodb-2026.12.03.graph1'/rel)==h,rel
for name,h in b['additional_readonly_sources_sha256'].items():assert sha(Path(name))==h,name
assert sha(D.parent/'finalization/input/README_before013.md')==b['readme_sha256']
manifest={}
for line in (D/'SHA256SUMS').read_text().splitlines():
 h,rel=line.split('  ',1);assert sha(D/rel)==h,rel;manifest[rel]=h
assert set(manifest)=={str(f.relative_to(D)) for f in D.rglob('*') if f.is_file() and f.name!='SHA256SUMS' and '__pycache__' not in f.parts}
assert (D/'sources/zbc29195.pdf').read_bytes().startswith(b'%PDF')
for n in ['figure-page-06.png','figure-page-07.png']:assert (D/'sources'/n).read_bytes().startswith(b'\x89PNG')
expected={'CPAD_1882':'P-1881','CPAD_1899':'P-1898','CPAD_1924':'P-1923','CPAD_1938':'P-1937','CPAD_1973':'P-1972'}
u=r('proposed_passport_updates.json');assert len(u)==5 and {x['record_id'] for x in u}==set(expected)
book={x['record_id']:x for x in r('sources/cpad-workbook-rows.json')['rows']}
prior={x['record_id']:x for x in r('sources/prior-passports.json')}
release={x['record_id']:x for x in r('sources/release-rows.json')}
for x in u:
 rid=x['record_id'];f=book[rid]['fields'];assert book[rid]['excel_row']==int(rid.split('_')[1])
 assert (f['Entry'],str(f['PMID']),f['Classification'])==(expected[rid],'25172508','Non-amyloid')
 assert x['cpad_entry']==expected[rid] and x['sequence']==f['Peptide']==prior[rid]['sequence']==release[rid]['sequence']
 assert 15<=x['length']<=49 and x['length']==len(x['sequence'])
 assert release[rid]['is_amyloid']=='False' and x['catalogue_label_present_verified']
 assert x['tht_window_verified'] and x['negative_morphology_window'] is None
 assert not any(x[k] for k in ['negative_direct_endpoint_verified','arm_window_verified','em_panel_for_this_peptide_found','negative_label_morphological_meaning_verified','pilot_admissible','decision_applied','source_label_conflict','exclusion_proposed','no_overlap_in_both_contours_verified'])
 assert x['independent_group_count'] is None and x['proposed_decision'].startswith('DEFER_')
 assert (x['pH'],x['temperature'],x['concentration_unit'])==(2.0,37,'µM')
 assert x['concentration_value']==(200 if rid=='CPAD_1973' else 500)
 assert all(x[k] is None for k in ['agitation','seeding','DMSO_final_fraction'])
 if rid=='CPAD_1973':assert not x['chemical_form_verified'] and all(x[k] is None for k in ['n_terminus','c_terminus','seq_effective'])
 else:assert x['chemical_form_verified'] and x['n_terminus']==x['c_terminus']=='free' and x['seq_effective']==x['sequence']
claims=[x for x in u if x['narrative_no_fibrils_claim']]
assert {x['record_id'] for x in claims}=={'CPAD_1899','CPAD_1938'}
assert all(x['narrative_claim_time_value']==7 and x['narrative_claim_method'] is None and x['negative_morphology_window'] is None for x in claims)
inv=r('figure_audit.json');assert len(inv)==11 and all(not x['usable_as_target_negative'] for x in inv)
fig4=next(x for x in inv if x['figure']=='Fig4B');assert len(fig4['materials'])==8 and 'F33-Q67' not in fig4['materials']
assert next(x for x in inv if x['figure']=='Fig1E')['materials']==['full_length_Gal7']
s=r('summary.json');assert (s['records_reviewed'],s['proposed_defer'],s['explicit_free_termini'])==(5,5,4)
assert not any(s[k] for k in ['negative_morphology_verified','new_admissions','applied_decisions','training_ready','model_fit_performed','prior_packages_modified','stage_complete','supplement_absence_proven','publisher_supplement_inventory_verified'])
assert (s['cohort_experiments'],s['positive'],s['conditional_negative'])==(30,25,5)
si=r('supplement_audit.json');assert not si['supplement_absence_proven'] and si['publisher_inventory']=='not_verified_access_restricted_captcha'
assert any(x.get('availability')=='access_restricted_captcha' for x in r('source_access_log.json'))
spec=importlib.util.spec_from_file_location('build_step3',D/'build_step3.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
with tempfile.TemporaryDirectory() as t:
 m.build(Path(t))
 for name in m.GENERATED:assert (D/name).read_bytes()==(Path(t)/name).read_bytes(),name
print('PASS: 5 records, 4 explicit free termini, 2 method-unresolved narrative claims, 0 verified negative morphology; reproducible outputs; frozen reviews/code/release:',len(b['frozen_review_files_sha256']),len(b['code_config_sha256']),len(b['release_sha256']))
