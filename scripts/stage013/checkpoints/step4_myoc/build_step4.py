"""Build deterministic MYOC P2 evidence audit outputs; no admission or training."""
from pathlib import Path
import argparse,json,csv
D=Path(__file__).resolve().parents[4]/'data/reviews/013/step4_myoc'
GENERATED=['proposed_passport_updates.json','proposed_passport_updates.tsv','timing_audit.json','timing_audit.tsv','supplement_audit.json','summary.json','REPORT.md']
def build(out):
 out=Path(out);out.mkdir(parents=True,exist_ok=True)
 def dump(n,x):(out/n).write_text(json.dumps(x,ensure_ascii=False,sort_keys=True,indent=2,allow_nan=False)+'\n')
 def emit(n,rows):
  dump(n+'.json',rows)
  with (out/(n+'.tsv')).open('w',newline='') as f:
   w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)),delimiter='\t',lineterminator='\n');w.writeheader()
   for r in rows:w.writerow({k:'' if v is None else json.dumps(v,ensure_ascii=False) if isinstance(v,(list,dict,bool)) else v for k,v in r.items()})
 emit('proposed_passport_updates',json.loads((D/'curation.json').read_text()))
 emit('timing_audit',[
  dict(evidence='Fig5a and Results',material='P2',value=20,unit='h',scope='initial ThT incubation',usable_as_AFM_age=False,reason='No Fig5c aliquot timestamp supplied'),
  dict(evidence='Results additional incubation',material='P2',value=72,unit='h',scope='additional ThT observation; data not shown',usable_as_AFM_age=False,reason='No link of Fig5c to extended sample; neither 72 nor summed 92 h assigned'),
  dict(evidence='General fibrillization Methods',material='myoc-OLF assay protocol',value='18–90',unit='h',scope='general assay termination range',usable_as_AFM_age=False,reason='Not an explicitly dated P2 Fig5c arm'),
  dict(evidence='AFM Methods',material='aggregation samples',value='a few hours',unit=None,scope='delay after unspecified assay termination to aliquot/deposition',usable_as_AFM_age=False,reason='Relative qualitative delay; start reference and numeric bounds unknown'),
  dict(evidence='AFM Methods',material='mica substrate',value=30,unit='min',scope='adsorption',usable_as_AFM_age=False,reason='Specimen preparation, not incubation window'),
  dict(evidence='AFM Methods',material='mica substrate',value=3,unit='s',scope='water rinse',usable_as_AFM_age=False,reason='Specimen preparation'),
  dict(evidence='AFM Methods',material='mica substrate',value='overnight',unit=None,scope='drying before imaging in air',usable_as_AFM_age=False,reason='Preparation after removal from incubation; not aggregation age')])
 dump('supplement_audit.json',dict(file='sources/supplement.docx',available=True,inventory='Figures S1–S10 and Table1 primers',review_scope='all extracted captions and tables; main Fig5 visually inspected',
  negative_AFM_S2_materials=['wild-type myoc-OLF','K398R myoc-OLF'],S2_usable_as_P2_negative=False,
  S10_P2_sequence='GLWVIYSTDEAKGAIVLSK',S10_scope='sequence and algorithm predictions, not experimental endpoint',
  terminal_chemistry_found=False,Fig5c_sample_age_found=False,primer_table_scope='MBP-OLF construct engineering, not synthetic P2 chemistry',
  supplement_absence_claim=False))
 dump('summary.json',dict(stage='013',checkpoint='step4_myoc',records_reviewed=1,negative_AFM_verified=1,linked_AFM_window_verified=0,terminal_chemistry_verified=0,proposed_defer=1,new_admissions=0,new_independent_groups=0,applied_decisions=0,cohort_experiments=30,positive=25,conditional_negative=5,training_ready=False,model_fit_performed=False,prior_packages_modified=False,stage_complete=False))
 (out/'REPORT.md').write_text((D/'report_source.md').read_text())
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--out',type=Path,required=True);build(a.parse_args().out)
