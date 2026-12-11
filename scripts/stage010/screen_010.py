"""Strict observation-level negative screening and joint context graph; no model use."""
import argparse
import collections
import itertools
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PACKAGE = ROOT / 'data/reviews/010'


def read(path):
    return json.loads(Path(path).read_text())


def sha(path):
    import hashlib
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump(path, value):
    Path(path).write_text(json.dumps(value, ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False) + '\n')


def tsv(path):
    import csv
    with Path(path).open() as stream:return list(csv.DictReader(stream, delimiter='\t'))


def emit(out, name, rows, columns=None):
    import csv
    dump(out / (name + '.json'), rows)
    columns = columns or list(rows[0])
    with (out / (name + '.tsv')).open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k: '' if v is None else json.dumps(v, ensure_ascii=False, sort_keys=True)
                             if isinstance(v, (list, dict, bool)) else v for k, v in row.items()})


def verify(project):
    base = read(PACKAGE / 'input/baseline.json')
    for rel, expected in {**base['frozen_review_files_sha256'], **base['old_code_sha256']}.items():
        if sha(project / rel) != expected:raise ValueError('Frozen input changed: ' + rel)
    release = project.parent / 'amylodb/data/releases/amylodb-2026.12.03.graph1'
    for rel, expected in base['release_sha256'].items():
        if sha(release / rel) != expected:raise ValueError('Release changed: ' + rel)
    snapshot = PACKAGE / 'input/README_before_010.md'
    if sha(snapshot) != base['readme_before_010_sha256']:raise ValueError('README009 snapshot changed')
    for line in (project / 'data/reviews/009/PROJECT_SHA256SUMS').read_text().splitlines():
        expected, rel = line.split('  ', 1)
        if sha(snapshot if rel == 'README.md' else project / rel) != expected:raise ValueError('Manifest009 mismatch: ' + rel)
    manifest = PACKAGE / 'SHA256SUMS'
    if manifest.exists():
        for line in manifest.read_text().splitlines():
            expected, rel = line.split('  ', 1)
            if sha(PACKAGE / rel) != expected:raise ValueError('Sealed010 changed: ' + rel)
    policy = read(ROOT / 'configs/stage010/screen_policy.json')
    old = read(project / 'configs/stage006/protocol.json')
    if any(old[k] != v for k, v in policy['sequence_rule'].items()):raise ValueError('Changed006 sequence rule')
    return {'frozen_review_files': len(base['frozen_review_files_sha256']), 'old_code_files': len(base['old_code_sha256']), 'release_files': len(base['release_sha256'])}


def material(oid, sequences, reviewed, policy):
    """Keep assay chains distinct from references and record-only sequences."""
    if oid in policy['unresolved_mixture_ids'] or (reviewed and (reviewed.get('unresolved_mixture') is True or reviewed.get('material_form') in ['mixture', 'hydrolysate', 'uncharacterized_fraction'])):
        return False, None, 'unresolved_mixture_or_hydrolysate'
    if reviewed and reviewed.get('assayed_sequence'):
        seq = reviewed['assayed_sequence']
        return not bool(set(seq) - set('ACDEFGHIKLMNPQRSTVWY')), seq, 'reviewed_assayed_sequence004'
    if len(sequences) != 1:return False, None, 'assayed_sequence_absent_or_multiple_chains_unresolved'
    row = sequences[0]
    if row['sequence_status'] not in policy['defined_material_sequence_statuses']:
        return False, None, 'reference_or_partial_sequence_not_verified_assayed_chain'
    # A complete source chain alone does not establish a fusion construct. Only an
    # explicit assayed-peptide status can override an empty reviewed004 chain.
    if reviewed and not reviewed['assayed_sequence'] and row['sequence_status'] != 'complete_assayed_peptide':
        return False, None, 'reviewed_assayed_construct_unresolved'
    seq = row['sequence']
    if not seq or set(seq) - set('ACDEFGHIKLMNPQRSTVWY'):return False, None, 'missing_or_noncanonical_assayed_sequence'
    return True, seq, 'release_' + row['sequence_status']


def classify(material_defined, evidence, overlap, audit_complete):
    """Do not confuse an existing-group contrast with an eligible independent group."""
    evidence_ok = material_defined and all(evidence.get(k) is True for k in
        ['source_available', 'negative_direct_endpoint_reverified', 'same_arm_verified', 'window_linked_to_arm'])
    if not material_defined:return 'defer_incomplete_evidence'
    if overlap:return 'candidate_existing_group_or_bridge'
    if evidence_ok and audit_complete:return 'candidate_independent_negative_group'
    return 'defer_incomplete_evidence'


def evidence_gates(passport, access):
    """Use direct endpoint windows only; foreign-arm/dye/grid times cannot pass."""
    cid=passport['candidate_id'];f=passport['fields']
    def verified(k):
        x=f[k]
        return x.get('arm_id')==cid and x['status']=='verified_primary_source'
    bounds=[f[k] for k in ['obs_time_min_h','obs_time_max_h']]
    window=(all(verified(k) for k in ['obs_time_min_h','obs_time_max_h','window_linked_to_arm']) and
            all(type(x['value']) in [int,float] and x['value']>0 and x.get('measurement_role')=='direct_endpoint_window' for x in bounds) and
            bounds[0]['value']<=bounds[1]['value'] and f['window_linked_to_arm']['value'] is True)
    return {'source_available':any(x['candidate_id']==cid and x['status']=='available' and x['scope']=='primary_main_text_4_pages' for x in access),
            'negative_direct_endpoint_reverified':verified('negative_direct_endpoint') and f['negative_direct_endpoint']['value'] is True,
            'same_arm_verified':verified('same_arm_verified') and f['same_arm_verified']['value'] is True,
            'window_linked_to_arm':window}


def components(ids, edges):
    parents = {x:x for x in ids}
    def find(x):
        while parents[x] != x:
            parents[x] = parents[parents[x]]; x = parents[x]
        return x
    for a,b in edges:
        a,b=find(a),find(b); parents[max(a,b)]=min(a,b)
    groups=collections.defaultdict(list)
    for x in sorted(ids):groups[find(x)].append(x)
    return sorted(groups.values())


def build_graph(project, records, mats, admissions, shortlist, out):
    """Include every004 DEFER, accepted009 deferrals and experimental controls."""
    policy=read(ROOT/'configs/stage010/screen_policy.json')
    features={x['case_id']:x for x in read(project/'data/reviews/005/results/features.json')}
    metadata={x['case_id']:x for x in read(project/'data/reviews/005/results/metadata.json')}
    old_groups={x['case_id']:x for x in read(project/'data/reviews/006/results/group_mapping.json')}
    nodes={}
    for cid,m in metadata.items():
        nodes[cid]={'node_id':cid,'role':'development','parents':m['parent_keys'],
            'family_keys':['beta_lactoglobulin'] if 'uniprot:P02754' in m['parent_keys'] else [],
            'pmids':[m['pmid']] if m['pmid'] else [],'blocks':[m['legacy_strict_block']],
            'seq_raw':features[cid]['seq_raw'],'seq_effective':features[cid]['seq_effective'],
            'reference_sequence':None,'sequence_basis':'frozen005_reviewed'}
    byrecord={x['record_id']:x for x in records}
    for oid,m in mats.items():
        if m['decision']!='DEFER':continue
        a=admissions[oid];parents=[]
        if re.fullmatch(r'[A-Z][A-Z0-9]{5,9}',m['reference'] or ''):parents=['uniprot:'+m['reference']]
        for ap in sorted(set(re.findall(r'AP\d{5}',oid+' '+m['reference']))):
            parent=byrecord.get(ap,{}).get('uniprot_id')
            if parent:parents.append('uniprot:'+parent)
        known=next((x for x in shortlist if x['candidate_id']==oid),None)
        seq=known['assayed_sequence'] if known else m['assayed_sequence'] or None
        nodes[oid]={'node_id':oid,'role':'deferred004','parents':sorted(set(parents)), 'family_keys':[],
            'pmids':[a['reviewed_pmid']] if a['reviewed_pmid'] else [],'blocks':[a['strict_block']],
            'seq_raw':seq,'seq_effective':seq,'reference_sequence':m['source_sequence'] or None,
            'sequence_basis':known['material_basis'] if known else 'assayed_unresolved_reference_retained_separately'}
    for x in read(project/'data/reviews/009/results/nodes.json'):
        if x['node_id'] in nodes:continue
        nodes[x['node_id']]={'node_id':x['node_id'],'role':x['role'],'parents':x['parent_keys'],
            'family_keys':x['family_keys'],'pmids':x['pmids'],'blocks':x['strict_blocks'],
            'seq_raw':x['seq_raw'],'seq_effective':x['seq_effective'],'reference_sequence':None,'sequence_basis':'frozen009'}
    for x in read(PACKAGE/'input/extra_context_nodes.json'):
        x=dict(x);x.pop('source_basis');nodes[x['node_id']]={**x,'role':'experimental_context010','reference_sequence':None,'sequence_basis':'unresolved_context_only'}
    oldpairs={tuple(sorted([x['case_a'],x['case_b']])):x for x in read(project/'data/reviews/006/results/sequence_edge_decisions.json')}
    sys.path.insert(0,str(project/'scripts/stage009'));sys.path.insert(0,str(project/'scripts/stage006'))
    from audit_009 import sequence_decision
    from alignments_006 import all_optima
    align_config=read(project/'configs/stage005/homology.json')
    pairs=[]
    for a,b in itertools.combinations(sorted(nodes),2):
        na,nb=nodes[a],nodes[b];reasons=[]
        for field in ['parents','family_keys','pmids','blocks']:
            common=sorted(set(na[field]) & set(nb[field]))
            if common:reasons.append({'rule':'shared_'+field,'values':common})
        if (a,b) in oldpairs:
            old=oldpairs[a,b]
            seqedge=old['sequence_homology_edge'];ambiguous=old['ambiguous_alt_optimum_pair'];viewstatus='frozen006_all_optima';identical=any(na['seq_'+v] and na['seq_'+v]==nb['seq_'+v] for v in ['raw','effective'])
        else:
            d=sequence_decision(na,nb,policy['sequence_rule'],align_config,all_optima)
            seqedge=d['sequence_homology_edge'];ambiguous=d['ambiguous_alt_optimum_pair'];viewstatus=d['views'];identical=d['identical_sequence_edge']
        if seqedge:reasons.append({'rule':'sequence_filter006_all_optima','values':[]})
        if identical:reasons.append({'rule':'identical_assayed_sequence','values':[]})
        pairs.append({'a':a,'b':b,'reasons':reasons,'sequence_edge':seqedge,'ambiguous_alt_optimum_pair':ambiguous,'sequence_audit':viewstatus,'known_edge':bool(reasons)})
    comp_rows=[];overlaps=[]
    for contour in ['group_primary','group_conservative_ig']:
        edges=[(p['a'],p['b']) for p in pairs if p['known_edge']]
        edges.extend((a,b) for a,b in itertools.combinations(sorted(old_groups),2) if old_groups[a][contour]==old_groups[b][contour])
        comps=components(nodes,edges)
        for index,c in enumerate(comps):
            olds=sorted(set(c)&set(old_groups));oldids=sorted({old_groups[x][contour] for x in olds})
            comp_rows.append({'contour':contour,'component_index':index,'members':c,'old_cases':olds,'old_group_ids':oldids,'independence_certified':False})
            for cid in sorted(set(c)-set(old_groups)):
                overlaps.append({'node_id':cid,'contour':contour,'old_cases':olds,'old_group_ids':oldids,
                    'no_old_component_overlap':False if olds else None,'graph_audit_complete':False,
                    'limitation':'Positive known overlap' if olds else 'Unresolved assayed sequences/annotations of context nodes; absence of known edges is not independence'})
    emit(out,'joint_pair_audit',pairs);emit(out,'joint_components',comp_rows);emit(out,'joint_overlap_audit',overlaps)
    emit(out,'joint_nodes',list(nodes.values()))
    return overlaps,{'nodes':len(nodes),'pairs':len(pairs),'deferred004_nodes':sum(n['role']=='deferred004' for n in nodes.values()),
        'unresolved_sequence_pairs':sum(p['sequence_edge'] is None for p in pairs),
        'known_components':{c:sum(x['contour']==c for x in comp_rows) for c in ['group_primary','group_conservative_ig']},
        'old_groups_merged_by_context':{c:[x['old_group_ids'] for x in comp_rows if x['contour']==c and len(x['old_group_ids'])>1] for c in ['group_primary','group_conservative_ig']}}


def build(project,out):
    project,out=Path(project),Path(out);frozen=verify(project)
    if out.resolve().is_relative_to((project/'data/reviews').resolve()) or out.resolve().is_relative_to((project.parent/'amylodb').resolve()):raise ValueError('Sealed data is protected')
    out.mkdir(parents=True,exist_ok=True)
    if any(out.iterdir()):raise ValueError('Output must be empty')
    policy=read(ROOT/'configs/stage010/screen_policy.json')
    r=project.parent/'amylodb/data/releases/amylodb-2026.12.03.graph1'
    records,assays,sequences=[tsv(r/f) for f in ['records.tsv','assays.tsv','observation_sequences.tsv']]
    mats={x['observation_id']:x for x in tsv(project/'data/reviews/004/results/materials.tsv')}
    admissions={x['observation_id']:x for x in tsv(project/'data/reviews/004/results/pilot_admission.tsv')}
    queue008=read(project/'data/reviews/008/results/candidate_expansion_queue.json')
    deferred={o for o,a in admissions.items() if a['decision']=='DEFER'}
    if deferred!={x['observation_id'] for x in queue008} or len(deferred)!=34:raise ValueError('DEFER004/008 mismatch')
    labels=read(project/'data/reviews/005/results/labels.json')
    if len(records)!=6533 or len(assays)!=218 or len(labels)!=30 or sum(x['model_label'] for x in labels)!=25:raise ValueError('Population mismatch')
    admitted={x['observation_id'] for x in admissions.values() if x['decision']=='ADMIT'}
    seqindex=collections.defaultdict(list)
    for x in sequences:seqindex[x['observation_id']].append(x)
    rec_rows=[]
    for x in records:
        negative=x['experimental_label']=='non-amyloid'
        links=sorted({a['observation_id'] for a in assays if a['record_id']==x['record_id']})
        if not negative:status='not_negative_record_label'
        elif links:status='route_to_explicit_observation_links'
        elif not x['sequence']:status='missing_sequence_and_assay_link'
        else:status='record_label_and_sequence_only_no_assay_link'
        rec_rows.append({'record_id':x['record_id'],'source_db':x['source_db'],'experimental_label':x['experimental_label'],
            'sequence_length':len(x['sequence']),'record_sequence_present':bool(x['sequence']),
            'material_defined_for_assay':None,'source_pmids':x['source_pmids'],'pmid':x['pmid'],
            'observation_links':links,'status':status,'new_admission':False})
    assay_rows=[];shortlist=[]
    for i,x in enumerate(assays):
        oid=x['observation_id'];defined,seq,basis=material(oid,seqindex[oid],mats.get(oid),policy)
        if x['label']!=policy['negative_label']:status='not_negative_assay'
        elif x['endpoint']!=policy['target_endpoint']:status='different_endpoint'
        elif oid in admitted:status='already_in_development_cohort'
        elif not defined:status='excluded_undefined_assayed_material'
        else:
            status='priority_defined_material'
            shortlist.append({'candidate_id':oid,'assayed_sequence':seq,'sequence_length':len(seq),'material_defined':True,
                'material_basis':basis,'source_url':x['reference'],'source_pmid':x['assay_pmid']})
        assay_rows.append({'row':i,'observation_id':oid,'label':x['label'],'endpoint':x['endpoint'],
            'material_defined':defined,'assayed_sequence':seq,'material_basis':basis,'status':status,'new_admission':False})
    if len({s['candidate_id'] for s in shortlist})!=len(shortlist):raise ValueError('Duplicate priority observation')
    passports={x['candidate_id']:x for x in read(PACKAGE/'input/source_passports.json')}
    if set(passports)!={s['candidate_id'] for s in shortlist}:raise ValueError('Passport coverage mismatch')
    overlap,graph=build_graph(project,records,mats,admissions,shortlist,out)
    for s in shortlist:
        p=passports[s['candidate_id']];f=p['fields'];links=[x for x in overlap if x['node_id']==s['candidate_id']]
        has_overlap=any(x['no_old_component_overlap'] is False for x in links)
        evidence=evidence_gates(p,read(PACKAGE/'input/source_access.json'))
        s.update(classification=classify(s['material_defined'],evidence,has_overlap,False),
            evidence_status=p['evidence_status'],negative_endpoint_status=f['negative_direct_endpoint']['status'],
            observation_window_h=None,window_status='unresolved_EM_age',source_access='available_main_text; supplement_access_restricted',
            group_links=links,required=p['required'],new_admission=False)
    defer_rows=[{'observation_id':oid,'source_label':admissions[oid]['source_label'],'stage004_decision':'DEFER','stage008_decision':'DEFER',
        'stage010_role':'defined_material_existing_group_review' if oid in passports else 'context_node_not_promoted',
        'reason_codes004':admissions[oid]['reason_codes'],'assayed_sequence004_present':bool(mats[oid]['assayed_sequence'])} for oid in sorted(deferred)]
    emit(out,'record_screen',rec_rows);emit(out,'assay_screen',assay_rows);emit(out,'deferred_context_inventory',defer_rows)
    emit(out,'shortlist',shortlist,['candidate_id','assayed_sequence','sequence_length','material_defined','material_basis','source_url','source_pmid','classification','evidence_status','negative_endpoint_status','observation_window_h','window_status','source_access','group_links','required','new_admission'])
    summary={'stage':'010','training_ready':False,'model_fit_performed':False,'cohort_n':30,'positive':25,'conditional_negative':5,
        'records':len(records),'assays':len(assays),'record_screen_counts':dict(sorted(collections.Counter(x['status'] for x in rec_rows).items())),
        'assay_screen_counts':dict(sorted(collections.Counter(x['status'] for x in assay_rows).items())),
        'negative_records':sum(x['experimental_label']=='non-amyloid' for x in records),
        'negative_record_source_pmids_available':sum(x['experimental_label']=='non-amyloid' and bool(x['pmid'] or x['source_pmids']) for x in records),
        'shortlist_n':len(shortlist),'independent_negative_candidates':sum(x['classification']=='candidate_independent_negative_group' for x in shortlist),
        'existing_group_candidates':sum(x['classification']=='candidate_existing_group_or_bridge' for x in shortlist),
        'new_admissions':0,'graph':graph,'frozen_checks':frozen,'review_status':'awaiting_user_shortlist_review; no expansion authorized by this result'}
    dump(out/'summary.json',summary)
    from report_010 import write_report
    write_report(out,summary)
    return summary


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--project',type=Path,default=ROOT);parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args();print(json.dumps(build(args.project,args.out),ensure_ascii=False))
