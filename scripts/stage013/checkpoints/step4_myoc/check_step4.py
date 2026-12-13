"""Self-check of MYOC provenance, non-transfer, reproducibility and frozen inputs."""
from pathlib import Path
import hashlib,json,tempfile,importlib.util,sys,zipfile,xml.etree.ElementTree as ET
sys.dont_write_bytecode=True
D=Path(__file__).resolve().parents[4]/'data/reviews/013/step4_myoc'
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
assert (D/'sources/figure5.jpg').read_bytes().startswith(b'\xff\xd8')
with zipfile.ZipFile(D/'sources/supplement.docx') as z:
 doc=ET.fromstring(z.read('word/document.xml')); ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
 text='\n'.join(''.join(n.text or '' for n in para.findall('.//w:t',ns)) for para in doc.findall('.//w:p',ns));assert 'S10' in text and 'P2' in text
assert 'PMC3946817' in (D/'sources/article.html').read_text()
u=r('proposed_passport_updates.json');assert len(u)==1;x=u[0]
f=r('sources/cpad-workbook-rows.json')['rows'][0];prior=r('sources/prior-passports.json')[0];release=r('sources/release-rows.json')[0]
assert f['excel_row']==1861 and (f['fields']['Entry'],str(f['fields']['PMID']),f['fields']['Classification'])==('P-1860','24333014','Non-amyloid')
assert x['record_id']==f['record_id']==prior['record_id']==release['record_id']=='CPAD_1861'
assert x['sequence']==f['fields']['Peptide']==prior['sequence']==release['sequence']=='GLWVIYSTDEAKGAIVLSK'
assert x['sequence_length']==len(x['sequence'])==19 and release['is_amyloid']=='False'
assert x['negative_direct_endpoint_verified'] and x['same_material_P2_verified'] and x['sequence_identity_verified']
assert not any(x[k] for k in ['chemical_form_verified','arm_window_verified','pilot_admissible','decision_applied','label_changed','provenance_transferred_from_graph_or_sequence','P2_100fold_dilution_verified'])
assert all(x[k] is None for k in ['n_terminus','c_terminus','seq_effective','modifications','negative_morphology_window','afm_sampling_delay_numeric','afm_termination_reference','solvent_final_fraction','agitation','seeding'])
assert (x['concentration_value'],x['concentration_unit'],x['stock_concentration_value'],x['stock_concentration_unit'])==(500,'µM',5,'mg/mL')
assert (x['pH'],x['temperature'])==(7.2,36) and '200 mM NaCl' in x['buffer']
assert (x['tht_initial_window_value'],x['tht_additional_incubation_value'])==(20,72)
a=r('timing_audit.json');assert len(a)==7 and all(not row['usable_as_AFM_age'] for row in a)
w=r('sources/context-path-witnesses.json');assert len(w)==2 and {row['contour'] for row in w}=={'group_primary','group_conservative_ig'}
for row in w:
 assert json.loads(row['context_path_to_development'])==['CPAD:CPAD_1861','C-8b7d6717873dbc1d']
 e=json.loads(row['edge_reasons']);assert e==[[{'rule':'shared_parents_context','values':['uniprot:Q99972']}]]
 assert row['provenance_transferred']=='false' and row['independence_certified']=='false'
assert x['known_context_overlap'] and x['new_independent_group_count']==0
si=r('supplement_audit.json');assert si['available'] and not any(si[k] for k in ['S2_usable_as_P2_negative','terminal_chemistry_found','Fig5c_sample_age_found'])
s=r('summary.json');assert (s['records_reviewed'],s['negative_AFM_verified'],s['proposed_defer'])==(1,1,1)
assert not any(s[k] for k in ['linked_AFM_window_verified','terminal_chemistry_verified','new_admissions','new_independent_groups','applied_decisions','training_ready','model_fit_performed','prior_packages_modified','stage_complete'])
assert (s['cohort_experiments'],s['positive'],s['conditional_negative'])==(30,25,5)
spec=importlib.util.spec_from_file_location('build_step4',D/'build_step4.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
with tempfile.TemporaryDirectory() as t:
 m.build(Path(t))
 for name in m.GENERATED:assert (D/name).read_bytes()==(Path(t)/name).read_bytes(),name
print('PASS: CPAD_1861; direct negative AFM verified; linked AFM age/terminal chemistry unresolved; existing MYOC in both contours; reproducible outputs; frozen reviews/code/release:',len(b['frozen_review_files_sha256']),len(b['code_config_sha256']),len(b['release_sha256']))
