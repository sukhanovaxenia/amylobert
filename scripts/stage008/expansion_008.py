"""Read-only candidate inventory, provisional graph and explicit matching gaps."""
from collections import Counter, defaultdict
import itertools
import sys
from common_008 import read, dump, emit, digest, tsv, PACKAGE


def admission_gate(evidence):
    required = ['material_resolved','negative_direct_endpoint','window_linked_to_arm',
                'same_arm_verified','group_audit_complete','no_old_component_overlap']
    missing = [k for k in required if evidence.get(k) is not True]
    return {'eligible_new_independent_group': not missing, 'missing_requirements': missing}


def components(nodes, edges):
    parent = {n:n for n in nodes}
    def find(n):
        while parent[n]!=n:
            parent[n]=parent[parent[n]];n=parent[n]
        return n
    for a,b in edges:
        ra,rb=find(a),find(b)
        parent[max(ra,rb)]=min(ra,rb)
    groups=defaultdict(list)
    for n in sorted(nodes):groups[find(n)].append(n)
    return sorted(groups.values())


def candidate_graph(project,data,negative,out):
    sys.path.insert(0,str(project/'scripts/stage006'))
    from alignments_006 import all_optima, threshold_pass
    config=read(project/'configs/stage006/protocol.json')
    ac=read(project/'configs/stage005/homology.json')
    materials={r['observation_id']:r for r in tsv(project/'data/reviews/004/results/materials.tsv')}
    admissions={r['observation_id']:r for r in tsv(project/'data/reviews/004/results/pilot_admission.tsv')}
    nodes={c:{'raw':f['seq_raw'],'effective':f['seq_effective'],'parents':data['metadata'][c]['parent_keys'],
              'block':data['metadata'][c]['legacy_strict_block'],'old':True} for c,f in data['features'].items()}
    for r in negative:
        obs=r['observation_id'];m=materials[obs]
        # Do not silently fill the absent reviewed effective sequence from a reference.
        nodes[obs]={'raw':m['source_sequence'] or None,'effective':m['assayed_sequence'] or None,
                    'parents':['uniprot:'+m['reference']] if m['reference'] else [],
                    'block':admissions[obs]['strict_block'],'old':False}
    new_ids=sorted(r['observation_id'] for r in negative); old_ids=sorted(data['features'])
    pairs=list(itertools.product(new_ids,old_ids))+list(itertools.combinations(new_ids,2))
    audit,links=[],[];cache={}
    for a,b in pairs:
        na,nb=nodes[a],nodes[b];reasons=[]
        if set(na['parents']) & set(nb['parents']):reasons.append('shared_parent')
        if na['block'] and na['block']==nb['block']:reasons.append('shared_strict_block')
        passing,uncertain=[],[]
        for view in ['raw','effective']:
            sa,sb=na[view],nb[view]
            row={'candidate_a':a,'candidate_or_case_b':b,'sequence_view':view,
                 'length_a':len(sa) if sa else None,'length_b':len(sb) if sb else None,
                 'optimal_count':None,'passing_optima':None,'identity_min':None,'identity_max':None,
                 'coverage_a_min':None,'coverage_b_min':None,'ambiguous':False,'sequence_edge':False,'status':None}
            if sa and sb and sa==sb:reasons.append('identical_'+view)
            if not sa or not sb:
                row['status']='unresolved_sequence_view';uncertain.append(view)
            elif min(len(sa),len(sb))<config['min_seq_len']:
                row['status']='short_chain_no_alignment_edge'
            else:
                key=(sa,sb)
                if key not in cache:
                    try:cache[key]=all_optima(sa,sb,'global',ac,config)
                    except ValueError:cache[key]=None
                opts=cache[key]
                if opts is None:
                    row['status']='optimum_enumeration_unresolved';uncertain.append(view)
                else:
                    passes=[threshold_pass(o,config) for o in opts]
                    ambiguous=any(passes) and not all(passes)
                    row.update(optimal_count=len(opts),passing_optima=sum(passes),
                               identity_min=min(o['identity'] for o in opts),identity_max=max(o['identity'] for o in opts),
                               coverage_a_min=min(o['coverage_a'] for o in opts),coverage_b_min=min(o['coverage_b'] for o in opts),
                               ambiguous=ambiguous,sequence_edge=bool(opts) and all(passes),status='all_optima_checked')
                    if ambiguous:uncertain.append(view)
                    if row['sequence_edge']:passing.append(view)
            audit.append(row)
        # Additional edges are only certain when both views are resolved and consistent.
        if passing and not uncertain:reasons.append('sequence_filter_all_optima')
        links.append({'candidate_a':a,'candidate_or_case_b':b,'mandatory_or_confirmed_reasons':sorted(set(reasons)),
                      'edge_confirmed':bool(reasons),'passing_views':passing,'unresolved_views':uncertain,
                      'independence_certified':False})
    mappings=[];counts={}
    for contour in ['group_primary','group_conservative_ig']:
        edges=[(a,b) for a,b in itertools.combinations(old_ids,2) if data['groups'][a][contour]==data['groups'][b][contour]]
        edges.extend((r['candidate_a'],r['candidate_or_case_b']) for r in links if r['edge_confirmed'])
        groups=components(nodes,edges);counts[contour]=len(groups)
        for group in groups:
            if not set(group)&set(new_ids):continue
            for candidate in sorted(set(group)&set(new_ids)):
                old=sorted(set(group)&set(old_ids))
                mappings.append({'candidate':candidate,'contour':contour,'provisional_component':digest(group),
                                 'component_members':group,'old_cases':old,
                                 'old_group_ids':sorted({data['groups'][c][contour] for c in old}),
                                 'known_existing_component_overlap':bool(old),
                                 'status':'existing_group_addition' if old else 'no_known_overlap_but_effective_sequence_unresolved',
                                 'independence_certified':False})
    emit(out,'candidate_alignment_audit',audit);emit(out,'candidate_group_links',links)
    emit(out,'candidate_component_audit',mappings)
    return {'candidate_pairs':len(pairs),'alignment_view_audits':len(audit),'provisional_components_including_deferred':counts,
            'certified_new_independent_groups':0,'unresolved_effective_sequences':len(new_ids)}


def compare_conditions(a,b):
    equal,different,unknown,not_applicable=[],[],[],[]
    for k in sorted(set(a)|set(b)):
        av,bv=a.get(k),b.get(k)
        if av==bv=='not_applicable':not_applicable.append(k)
        elif av is None or bv is None or av=='unknown' or bv=='unknown':unknown.append(k)
        elif av==bv:equal.append(k)
        else:different.append(k)
    status='matched_as_reported' if not different and not unknown else 'partially_matched' if equal else 'insufficient_information'
    if 'concentration_dimension' in different:status='not_comparable'
    return {'status':status,'equal_fields':equal,'different_fields':different,'unknown_fields':unknown,'not_applicable_fields':not_applicable}


def matching(data,out):
    def conditions(cid):
        f,m=data['features'][cid],data['metadata'][cid]
        return {'concentration_dimension':None if f['concentration_is_missing'] else f['concentration_dimension'],
                'concentration_mass_mg_ml':f['concentration_mass_mg_ml'] if f['concentration_dimension']=='mass_per_volume' else ('not_applicable' if f['concentration_dimension']=='molar' else None),
                'concentration_molar_um':f['concentration_molar_um'] if f['concentration_dimension']=='molar' else ('not_applicable' if f['concentration_dimension']=='mass_per_volume' else None),
                'ph':f['ph'],'temperature':f['temperature_c'],'nacl_mm':f['nacl_mm'],
                'buffer_complete_composition':m['buffer_components'] if m['buffer_status']=='complete' else None,
                'obs_time_min_h':f['obs_time_min_h'],'obs_time_max_h':f['obs_time_max_h'],
                'window_type':f['obs_time_type'],'window_relation':m['window_relation'],
                'agitation':f['agitation_category'],'agitation_rpm':f['agitation_rpm'],
                'seeding':f['seeding_category'],'residual_stock_fraction':f['final_stock_solvent_fraction'],
                'n_terminus':f['n_terminus'],'c_terminus':f['c_terminus'],
                'n_acetylation':f['chem_n_acetylation'],'c_amidation':f['chem_c_amidation'],
                'endpoint_metadata_for_matching_only':m['endpoint_type']}
    rows=[]
    for a,b in itertools.combinations(sorted(data['features']),2):
        if data['groups'][a]['group_primary']!=data['groups'][b]['group_primary'] or data['labels'][a]['label']==data['labels'][b]['label']:continue
        fa,fb=data['features'][a],data['features'][b]
        contrast='condition_contrast' if fa['seq_effective']==fb['seq_effective'] else 'sequence_contrast'
        rows.append({'case_a':a,'case_b':b,'observation_a':data['metadata'][a]['observation_id'],
                     'observation_b':data['metadata'][b]['observation_id'],'contrast':contrast,
                     **compare_conditions(conditions(a),conditions(b)),
                     'same_source':data['metadata'][a]['source']==data['metadata'][b]['source'],
                     'endpoint_a_metadata_only':data['metadata'][a]['endpoint_type'],'endpoint_b_metadata_only':data['metadata'][b]['endpoint_type'],
                     'needed':'Проверить неизвестные параметры по первичному протоколу; явно сохранить изменяемые факторы и различия окна. Никаких допусков/переноса условий.'})
    emit(out,'matched_conditions_plan',rows)
    coverage=[]
    negative=sorted({data['groups'][c]['group_primary'] for c in data['features'] if data['labels'][c]['model_label']==0})
    for group in negative:
        ids=[c for c in data['features'] if data['groups'][c]['group_primary']==group]
        n=sum(any(r['case_a']==c or r['case_b']==c for c in ids) for r in rows)
        coverage.append({'group_primary':group,'case_ids':sorted(ids),'opposite_label_pairs':n,
                         'limitation':'Нет допущенной положительной ветви в этой группе' if n==0 else 'Сопоставление неполное; неизвестные условия не равны совпадению'})
    emit(out,'matched_group_coverage',coverage)
    return len(rows)


def expansion(project,data,out):
    admissions=tsv(project/'data/reviews/004/results/pilot_admission.tsv')
    deferred=sorted((r for r in admissions if r['decision']=='DEFER'),key=lambda r:r['observation_id'])
    rechecks={r['observation_id']:r for r in read(PACKAGE/'input/source_rechecks.json')}
    queue=[]
    for r in deferred:
        recheck=rechecks.get(r['observation_id'])
        queue.append({'observation_id':r['observation_id'],'source_label':r['source_label'],'stage004_decision':r['decision'],
                      'stage008_proposal':'DEFER','reason_codes':r['reason_codes'],'needed_for_admission':r['needed_for_admission'],
                      'material_review':r['material_review'],'window_description':r['window_description'],
                      'primary_source_url':r['source_url'],'locator':r['review_locator'],
                      'stage008_source_recheck':recheck['status'] if recheck else 'not_rechecked_positive_queue_preserved',
                      'stage008_findings':recheck['finding'] if recheck else None,
                      'expansion_role':'existing_beta2m_component' if r['observation_id']=='029:B2M54-screen' else 'LALBA_shared_parent_pending_independence_audit' if 'LALBA' in r['observation_id'] else 'requires_material_endpoint_and_graph_review',
                      'new_admission':False,'new_independent_group':False})
    emit(out,'candidate_expansion_queue',queue)
    negative=[r for r in deferred if r['source_label']=='conditional_negative']
    graph=candidate_graph(project,data,negative,out)
    base=project.parent/'amylodb/data/releases/amylodb-2026.12.03.graph1'
    records=tsv(base/'records.tsv');assays=tsv(base/'assays.tsv'); known={r['observation_id']:r for r in admissions}
    scans=[]
    for r in records:
        status='candidate_requires_primary_assay_review' if r['experimental_label']=='non-amyloid' else 'not_negative_screen_candidate'
        scans.append({'record_id':r['record_id'],'source_db':r['source_db'],'experimental_label':r['experimental_label'],
                      'uniprot_id':r['uniprot_id'],'sequence_available':bool(r['sequence']),
                      'pmid':r['pmid'],'source_pmids':r['source_pmids'],'status':status,
                      'reason':'Record-level label is not an arm-linked negative endpoint with a window' if r['experimental_label']=='non-amyloid' else 'No explicit negative record label; absence is not a negative',
                      'admission':False,'independence_checked':False})
    emit(out,'release_record_inventory',scans)
    assay_scans=[]
    for i,r in enumerate(assays):
        obs=r['observation_id'];neg=r['label']=='conditional_negative'
        if not neg:status='not_negative_screen_candidate'
        elif r['endpoint']!='amyloid_fibrils':status='different_endpoint_not_eligible_as_fibril_negative'
        elif obs in known:status='already_'+known[obs]['decision'].lower()+'_004'
        else:status='new_assay_candidate_requires_primary_material_window_review'
        assay_scans.append({'release_assay_row':i,'observation_id':obs,'endpoint':r['endpoint'],'label':r['label'],
                            'status':status,'source_key':r['source_key'],'reference':r['reference'],
                            'readout_inherited':r['readout'],'conditions_inherited':r['conditions'],
                            'new_admission':False,'independence_checked':False,
                            'needed_for_admission': ('Установить точный молекулярный состав/последовательности alpha-casein fraction, прямой отрицательный endpoint и его окно; проверить гомологию/блоки.' if obs=='027:alpha-caseins-acid' else 'Установить конкретный исследованный материал/конструкцию SB, отрицательную морфологию именно pH2, срок отбора, концентрационную ветвь; проверить гомологию/блоки.' if obs=='027:SB-pH2' else 'Сохранить существующее решение либо проверить соответствие целевому endpoint; метка записи сама по себе недостаточна.')})
    emit(out,'release_assay_inventory',assay_scans)
    additions=[r for r in assay_scans if r['status']=='new_assay_candidate_requires_primary_material_window_review']
    emit(out,'new_assay_review_queue',additions,list(assay_scans[0]))
    pairs=matching(data,out)
    return {'deferred_candidates':len(queue),'deferred_negative_candidates':len(negative),
            'source_rechecks':len(rechecks),'new_admissions':0,'graph':graph,'matched_opposite_label_pairs':pairs,
            'release_records_scanned':len(records),'record_screen_counts':dict(sorted(Counter(r['status'] for r in scans).items())),
            'release_assays_scanned':len(assays),'assay_screen_counts':dict(sorted(Counter(r['status'] for r in assay_scans).items())),
            'new_assay_candidates':[r['observation_id'] for r in additions]}
