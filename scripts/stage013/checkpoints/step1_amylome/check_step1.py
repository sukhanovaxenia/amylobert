"""Check this local evidence checkpoint and frozen predecessors without fitting."""
from pathlib import Path
import hashlib,json
D=Path(__file__).resolve().parents[4]/'data/reviews/013/step1_amylome'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
r=lambda n:json.loads((D/n).read_text())
b=r('baseline.json');p=Path(b['project_root'])
for rel,h in {**b['frozen_review_files_sha256'],**b['code_config_sha256']}.items():assert sha(p/rel)==h,rel
for rel,h in b['release_sha256'].items():assert sha(p.parent/'amylodb/data/releases/amylodb-2026.12.03.graph1'/rel)==h,rel
assert sha(D.parent/'finalization/input/README_before013.md')==b['readme_sha256']
for line in (D/'SHA256SUMS').read_text().splitlines():
 h,rel=line.split('  ',1);assert sha(D/rel)==h,rel
assert (D/'sources/0915166107_Appendix.pdf').read_bytes().startswith(b'%PDF')
rows=r('table_s2_negative_rows.json');updates=r('proposed_passport_updates.json');controls=r('paired_controls_audit.json')
assert len(rows)==5 and len(updates)==8
assert {x['sequence'] for x in rows}=={'FERQHM','IHKAQN','ISMTTS','RNLTKD'}
assert {x['sequence']:x['obs_time_value'] for x in rows}=={'FERQHM':5,'IHKAQN':5,'ISMTTS':4,'RNLTKD':5}
assert [len(x['condition_list']) for x in rows if x['sequence']=='RNLTKD']==[2,5]
assert all(x['concentration_unit']=='mM' and x['seq_effective'] is None and x['n_terminus'] is None and x['c_terminus'] is None for x in rows)
assert all(x['proposed_arm_window_verified'] and x['proposed_negative_direct_endpoint_verified'] and not x['pilot_admissible'] and not x['update_applied_to_previous_package'] for x in updates)
assert [(x['negative'],x['reported_parameters_match']) for x in controls]==[('IHKAQN',True),('ISMTTS',False),('FERQHM',False)]
s=r('summary.json');assert not s['training_ready'] and not s['model_fit_performed'] and not s['stage_complete']
print('PASS: 8 records, 5 negative source rows, 3 paired controls; frozen reviews/code/release:',len(b['frozen_review_files_sha256']),len(b['code_config_sha256']),len(b['release_sha256']))
