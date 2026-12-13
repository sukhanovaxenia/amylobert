"""Validate provenance, assay separation, deterministic outputs and frozen inputs."""
from pathlib import Path
import hashlib,json,tempfile,importlib.util,sys,csv
sys.dont_write_bytecode=True
D=Path(__file__).resolve().parents[4]/'data/reviews/013/step2_ache'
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
for image in ['figure1.png','figure9.png']:assert (D/'sources'/image).read_bytes().startswith(b'\x89PNG\r\n\x1a\n')
expected={'CPAD_1747':('P-1746','AAFHRWSSYMVHWK','E2/A',2),'CPAD_1752':('P-1751','AEFHRWSSYMVHWA','K14/A',14)}
wb=r('sources/cpad-workbook-rows.json');book={x['record_id']:x for x in wb['rows']}
release={x['record_id']:x for x in r('sources/release-rows.json')}
u=r('proposed_passport_updates.json');assert len(u)==2 and {x['record_id'] for x in u}==set(expected)
html=(D/'sources/cpad-page59.html').read_text()
for x in u:
 rid=x['record_id'];entry,seq,mut,pos=expected[rid];f=book[rid]['fields']
 assert book[rid]['excel_row']==int(rid.split('_')[1])
 assert (f['Entry'],f['Peptide'],f['Mutant'],str(f['PMID']),f['Uniprot ID'])==(entry,seq,mut.replace('/',''),'18350169','P22303')
 assert f['Classification']=='Non-amyloid' and release[rid]['is_amyloid']=='False'
 assert release[rid]['sequence']==seq and (x['cpad_entry'],x['sequence'],x['mutation'])==(entry,seq,mut)
 wt='AEFHRWSSYMVHWK';assert seq==wt[:pos-1]+'A'+wt[pos:]
 assert 'id="Modal'+entry+'"' in html
 assert x['source_sequence_verified'] and x['catalogue_label_present_verified']
 assert not x['negative_label_meaning_verified'] and not x['negative_branch_identified']
 assert not x['negative_direct_endpoint_verified'] and x['negative_observation_window'] is None
 assert not x['decision_applied'] and not x['pilot_admissible'] and not x['independent_negative_group']
 assert x['proposed_decision']=='EXCLUDE_FROM_NEGATIVE_QUEUE_source_label_conflict'
 assert all(x[k] is None for k in ['seq_effective','n_terminus','c_terminus','modifications','purity'])
em=r('positive_em_branches.json');assert len(em)==2
for x in em:
 assert x['record_id'] in expected and x['label']=='positive' and x['outcome']=='amyloid_fibrils_observed'
 assert (x['concentration_value'],x['concentration_unit'],x['pH'],x['obs_time_value'],x['obs_time_unit'])==(200,'µM',7.2,36,'h')
 assert x['same_arm_window_verified'] and x['negative_stain_is_method_not_outcome']
 assert all(x[k] is None for k in ['temperature','agitation','seeding','NaCl','solvent_additives','seq_effective'])
 assert not x['admitted_to_pilot'] and not x['automatic_record_relabel']
assert all(not x['supports_negative'] and not x['transfer_to_negative_passport'] for x in r('assay_separation.json'))
s=r('summary.json');assert not any(s[k] for k in ['training_ready','model_fit_performed','stage_complete','prior_packages_modified','new_admissions','applied_exclusions','global_record_labels_changed'])
assert (s['cohort_experiments'],s['positive'],s['conditional_negative'])==(30,25,5)
spec=importlib.util.spec_from_file_location('build_step2',D/'build_step2.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
with tempfile.TemporaryDirectory() as t:
 m.build(Path(t))
 for name in m.GENERATED:assert (D/name).read_bytes()==(Path(t)/name).read_bytes(),name
print('PASS: 2 exact workbook/site/Fig1 mappings; 2 positive EM arms; no negative-window transfer; reproducible outputs; frozen reviews/code/release:',len(b['frozen_review_files_sha256']),len(b['code_config_sha256']),len(b['release_sha256']))
