"""Verify the frozen audit and run all nine checks with explicit README history."""
from pathlib import Path
import argparse,collections,csv,hashlib,json,os,re,subprocess,sys

ROOT=Path(__file__).resolve().parents[2]
FINAL=Path('data/reviews/013/finalization')

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def verify_manifest(root, manifest):
    """Reject missing, modified, duplicated or unsafe manifest entries."""
    names=set()
    for line in manifest.read_text().splitlines():
        digest,name=line.split('  ',1)
        relative=Path(name)
        if relative.is_absolute() or '..' in relative.parts or name in names:
            raise ValueError(f'Invalid manifest path: {name}')
        names.add(name)
        if not re.fullmatch('[0-9a-f]{64}',digest) or sha(root/relative)!=digest:
            raise ValueError(f'Checksum mismatch: {name}')
    if not names:
        raise ValueError('Empty manifest')
    return names

def promoted_text(text, checkpoint):
    """Apply only the two documented path adaptations to historical code."""
    text=text.replace('D=Path(__file__).resolve().parent',
        f"D=Path(__file__).resolve().parents[4]/'data/reviews/013/{checkpoint}'")
    for root_name in ['p','P']:
        text=text.replace(f"sha({root_name}/'README.md')",
            "sha(D.parent/'finalization/input/README_before013.md')")
    return text

def validate_final_state(root=ROOT):
    policy=json.loads((root/'configs/stage013/review_policy.json').read_text())
    if len(policy['checkpoints'])!=9:
        raise ValueError('Expected nine checkpoints')
    snapshot=root/FINAL/'input/README_before013.md'
    if sha(snapshot)!=policy['readme_before013_sha256']:
        raise ValueError('Historical README changed')
    project_paths=verify_manifest(root,root/FINAL/'PROJECT_SHA256SUMS')
    expected={'README.md','configs/stage013/review_policy.json',
              'scripts/stage013/verify_013.py','scripts/stage013/test_013.py'}
    latest={};events=0
    for step in policy['checkpoints']:
        folder=root/'data/reviews/013'/step['name']
        if sha(folder/'SHA256SUMS')!=step['manifest_sha256']:
            raise ValueError(f'Frozen manifest changed: {step["name"]}')
        names=verify_manifest(folder,folder/'SHA256SUMS')
        actual={str(f.relative_to(folder)) for f in folder.rglob('*')
                if f.is_file() and f.name!='SHA256SUMS' and '__pycache__' not in f.parts}
        if names!=actual:
            raise ValueError(f'Frozen inventory changed: {step["name"]}')
        baseline=json.loads((folder/'baseline.json').read_text())
        if baseline['readme_sha256']!=sha(snapshot):
            raise ValueError('README snapshot does not match checkpoint baseline')
        for item in step['scripts']:
            original=folder/item['frozen_file'];target=root/item['path']
            expected.add(item['path'])
            if sha(original)!=item['frozen_sha256']:
                raise ValueError(f'Frozen script changed: {original.name}')
            if promoted_text(original.read_text(),step['name'])!=target.read_text():
                raise ValueError(f'Undocumented code change: {item["path"]}')
        rows=json.loads((folder/'proposed_passport_updates.json').read_text())
        events+=len(rows)
        for row in rows:
            if row.get('pilot_admissible') is not False or row.get('decision_applied',False):
                raise ValueError('Unexpected admission or applied decision')
            latest[row['record_id']]=row
    if project_paths!=expected:
        raise ValueError('Unexpected publication inventory')
    counts=collections.Counter('EXCLUDE' if r['proposed_decision'].startswith('EXCLUDE_')
                               else 'DEFER' if r['proposed_decision'].startswith('DEFER')
                               else 'UNKNOWN' for r in latest.values())
    if (len(latest),events,counts)!=(436,678,{'DEFER':422,'EXCLUDE':14}):
        raise ValueError(f'Unexpected population: {len(latest)}, {events}, {counts}')
    summary=json.loads((root/'data/reviews/013/step9_insulin_b2m16537488/summary.json').read_text())
    for state in [policy,summary]:
        for key in ['training_ready','model_fit_performed','decisions_applied']:
            if state[key] is not False:
                raise ValueError(f'Unexpected state: {key}')
        if (state['cohort_experiments'],state['positive'],state['conditional_negative'],state['new_admissions'])!=(30,25,5,0):
            raise ValueError('Cohort changed')
    # Check the documented correction against the frozen primary evidence rows.
    amylome=json.loads((root/'data/reviews/013/step1_amylome/table_s2_negative_rows.json').read_text())
    rnl=[r for r in amylome if r['sequence']=='RNLTKD']
    if len(rnl)!=2 or not all(r['obs_time_value']==5 and r['obs_time_unit']=='week'
            and r['negative_direct_endpoint_verified'] and r['same_arm_observation_window_verified'] for r in rnl):
        raise ValueError('RNLTKD correction inconsistent with frozen evidence')
    return policy,dict(unique_records=len(latest),review_events=events,defer=counts['DEFER'],
                       proposed_exclusions=counts['EXCLUDE'],new_admissions=0,training_ready=False,
                       readme_history_explicit=True,publication_files=len(expected))

def run_checks(root=ROOT):
    policy,report=validate_final_state(root)
    results=[]
    env={**os.environ,'PYTHONDONTWRITEBYTECODE':'1','GIT_OPTIONAL_LOCKS':'0'}
    for step in policy['checkpoints']:
        result=subprocess.run([sys.executable,str(root/step['check_script'])],cwd=root,
                              env=env,text=True,capture_output=True,timeout=60)
        output=result.stdout+result.stderr
        if result.returncode:
            raise RuntimeError(f'{step["name"]} failed:\n{output}')
        match=re.search(r'Ran (\d+) tests?',output)
        results.append(dict(checkpoint=step['name'],passed=True,
                            unittest_count=int(match[1]) if match else None,
                            assertion_script=match is None))
        print(f'PASS {step["name"]}',flush=True)
    validate_final_state(root)
    report['checkpoint_checks']=results
    report['unittest_count']=sum(r['unittest_count'] or 0 for r in results)
    report['assertion_scripts']=sum(r['assertion_script'] for r in results)
    return report

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--report',type=Path,help='Optional verification receipt under .local/')
    args=parser.parse_args()
    if args.report and not args.report.resolve().is_relative_to((ROOT/'.local').resolve()):
        parser.error('Write the verification receipt under .local/, not frozen data/')
    report=run_checks()
    if args.report:
        args.report.parent.mkdir(parents=True,exist_ok=True)
        args.report.write_text(json.dumps(report,ensure_ascii=False,sort_keys=True,indent=2)+'\n')
    print(json.dumps(report,ensure_ascii=False,sort_keys=True))

if __name__=='__main__':
    main()
