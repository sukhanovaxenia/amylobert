"""Reproduce projection collisions and audit missingness without fitting."""
from collections import Counter, defaultdict
import itertools
import math
import struct
from common_008 import read, dump, emit, digest, inputs, specification, arguments, protect
from descriptors_008 import population, numeric_projection, AA


def old_projection(row, contract):
    values = []
    for spec in contract['descriptors']:
        v = row[spec['source']]
        if spec['derive'] == 'length':
            v = float(len(v))
        elif spec['kind'] == 'numeric' and v is not None:
            v = float(v)
        values.append([spec['name'], v])
    flags = {s['missing_source'] for s in contract['descriptors'] if s['missing_source']}
    for group in contract['extra_missing_flags'].values():
        flags.update(group)
    values.extend([k, row[k]] for k in sorted(flags))
    return values


def identity(data, cid):
    m, g = data['metadata'][cid], data['groups'][cid]
    return {'case_id': cid, 'observation_id': m['observation_id'], 'arm_code': m['arm_code'],
            'label': data['labels'][cid]['label'], 'group_primary': g['group_primary'],
            'group_conservative_ig': g['group_conservative_ig'], 'source': m['source']}


def collisions(data, signatures):
    buckets = defaultdict(list)
    for cid, sig in sorted(signatures.items()):
        buckets[sig].append(cid)
    return [{'signature_sha256': sig, 'case_ids': ids,
             'observations': [data['metadata'][c]['observation_id'] for c in ids],
             'positive': sum(data['labels'][c]['model_label'] for c in ids),
             'conditional_negative': sum(1 - data['labels'][c]['model_label'] for c in ids),
             'mixed_labels': len({data['labels'][c]['model_label'] for c in ids}) > 1}
            for sig, ids in sorted(buckets.items()) if len(ids) > 1]


def sequence_audit(project, data, out):
    desc = population(data['features']); contract = read(project / 'data/reviews/007/results/predictor_contract.json')
    old = {c: old_projection(f, contract) for c, f in data['features'].items()}
    old_collisions = collisions(data, {c: digest(v) for c, v in old.items()})
    if old_collisions != read(project / 'data/reviews/007/results/feature_signature_collisions.json'):
        raise ValueError('Stage007 collisions not reproduced')
    rows, mapping, chemistry = [], [], []
    for i, (cid, d) in enumerate(sorted(desc.items())):
        rows.append(numeric_projection(d)); mapping.append({'matrix_row_0based': i, **identity(data, cid)})
        chemistry.append({**identity(data, cid), 'raw_length': d['raw']['length'],
                          'effective_length': d['effective']['length'], 'tag_length': d['tag_only']['length'],
                          'raw_status': d['raw']['status'], 'effective_status': d['effective']['status'],
                          'raw_unresolved_positions': d['raw']['unresolved_positions'],
                          'effective_unresolved_positions': d['effective']['unresolved_positions'],
                          'tag_decomposition_status': d['tag_decomposition_status'],
                          'chemistry': d['chemistry'], 'ptm_status_metadata': data['metadata'][cid]['ptm_status'],
                          'variant_metadata': data['metadata'][cid]['variant'],
                          'source_construct_not_necessarily_wild_type': True})
    combined = {c: digest({'projection007': old[c], 'composition': numeric_projection(d)}) for c, d in desc.items()}
    new_collisions = collisions(data, combined)
    comp_only = collisions(data, {c: digest(numeric_projection(d)) for c, d in desc.items()})
    comparison = []
    for row in old_collisions:
        for a, b in itertools.combinations(row['case_ids'], 2):
            comparison.append({'case_a': a, 'case_b': b,
                               'sequence_a': data['features'][a]['seq_effective'],
                               'sequence_b': data['features'][b]['seq_effective'],
                               'opposite_labels': data['labels'][a]['label'] != data['labels'][b]['label'],
                               'count_differences_b_minus_a': {aa: desc[b]['effective']['count_' + aa] - desc[a]['effective']['count_' + aa]
                                                              for aa in AA if desc[a]['effective']['count_' + aa] != desc[b]['effective']['count_' + aa]},
                               'collision_retained_with_composition': combined[a] == combined[b],
                               'interpretation': 'input_distinguishability_only_not_causality_or_predictive_validation'})
    emit(out, 'sequence_descriptors_candidate', rows)
    emit(out, 'descriptor_row_mapping', mapping)
    emit(out, 'representation_audit', chemistry)
    dump(out / 'descriptor_specification.json', specification())
    emit(out, 'collisions_007_reproduced', old_collisions)
    emit(out, 'collisions_augmented_diagnostic', new_collisions, list(old_collisions[0]))
    emit(out, 'collisions_composition_only', comp_only, list(old_collisions[0]))
    emit(out, 'collision_comparison', comparison)
    return {'old_collision_groups': len(old_collisions), 'old_mixed_collision_groups': sum(x['mixed_labels'] for x in old_collisions),
            'augmented_collision_groups': len(new_collisions), 'composition_only_collision_groups': len(comp_only),
            'augmented_mixed_collision_groups': sum(x['mixed_labels'] for x in new_collisions),
            'descriptor_columns': len(rows[0]), 'all_canonical_sequences': all(d[v]['status'] == 'complete' for d in desc.values() for v in ['raw','effective']),
            'tag_verified_cases': sum(d['tag_decomposition_status'] == 'verified_N_terminal_tag_plus_raw' for d in desc.values())}


PARAMS = {
    'ph': ('ph_is_missing', ['ph']),
    'temperature': ('temperature_c_is_missing', ['temperature_c', 'temperature_category']),
    'concentration': ('concentration_is_missing', ['concentration_dimension', 'concentration_value', 'concentration_unit', 'concentration_mass_mg_ml', 'concentration_molar_um']),
    'nacl': ('nacl_is_missing', ['nacl_mm']),
    'ionic_strength': ('ionic_strength_is_missing', ['ionic_strength_mm']),
    'agitation': ('agitation_is_missing', ['agitation_category', 'agitation_rpm', 'agitation_rpm_is_missing']),
    'seeding': ('seeding_is_missing', ['seeding_category', 'seed_percent', 'seed_percent_basis']),
    'stock_solvent': ('stock_solvent_is_missing', ['stock_solvent']),
    'final_stock_solvent_fraction': ('final_stock_solvent_fraction_is_missing', ['final_stock_solvent_fraction']),
    'observation_window': ('obs_time_is_missing', ['obs_time_type', 'obs_time_min_h', 'obs_time_max_h', 'obs_time_numeric_is_missing'])}


def parameter_status(f, name):
    flag, keys = PARAMS[name]
    if f[flag]:
        return 'numeric_missing_qualitative_only' if name == 'temperature' and f['temperature_category'] != 'unknown' else 'unknown'
    if name == 'observation_window':
        return {'range': 'range_only', 'approximate': 'approximate', 'exact': 'exact'}.get(f['obs_time_type'], f['obs_time_type'])
    if name == 'agitation' and f['agitation_rpm_is_missing']:
        return 'qualitative_only'
    return 'reported'


def missingness(data, out):
    rows, buckets, joint = [], defaultdict(list), defaultdict(list)
    for cid, f in sorted(data['features'].items()):
        statuses = {k: parameter_status(f, k) for k in PARAMS}
        sig = digest(statuses)
        row = {**identity(data, cid), 'pattern_id': sig, **{k + '_status': v for k,v in statuses.items()},
               'missing_flags': {k: f[flag] for k,(flag,_) in PARAMS.items()},
               'values_as_reported': {k: {v: f[v] for v in keys} for k,(_,keys) in PARAMS.items()},
               'window_relation': data['metadata'][cid]['window_relation'],
               'window_raw': data['metadata'][cid]['obs_time_raw']}
        rows.append(row)
        for axis in ['label','group_primary','group_conservative_ig','source','pattern_id']:
            buckets[(axis,row[axis])].append(cid)
        joint[(row['source'],row['group_primary'],sig)].append(cid)
    summaries, limitations = [], []
    for (axis,value), ids in sorted(buckets.items()):
        pos = sum(data['labels'][c]['model_label'] for c in ids)
        summaries.append({'axis':axis,'value':value,'n_cases':len(ids),'positive':pos,'conditional_negative':len(ids)-pos,
                          'n_primary_groups':len({data['groups'][c]['group_primary'] for c in ids}),
                          'n_conservative_groups':len({data['groups'][c]['group_conservative_ig'] for c in ids}),
                          'n_sources':len({data['metadata'][c]['source'] for c in ids}),
                          'missing_counts':{k:sum(data['features'][c][flag] for c in ids) for k,(flag,_) in PARAMS.items()},
                          'case_ids':ids})
    for (source,group,sig), ids in sorted(joint.items()):
        pos = sum(data['labels'][c]['model_label'] for c in ids)
        reasons = ['ONE_SOURCE_ONE_PARENT_GROUP', 'ONLY_30_CASES_THREE_NEGATIVE_GROUPS_GLOBALLY']
        if pos in (0,len(ids)):
            reasons.append('NO_WITHIN_STRATUM_LABEL_CONTRAST')
        else:
            reasons.append('BOTH_LABELS_BUT_NO_INDEPENDENT_REPLICATION_OF_THIS_STRATUM')
        missing_keys = [k for k,(flag,_) in PARAMS.items() if all(data['features'][c][flag] for c in ids)]
        if len(ids) == 1: reasons.append('SINGLE_OBSERVATION')
        if 'concentration' in missing_keys and all(data['metadata'][c]['observation_id'].startswith('hCT-') for c in ids):
            reasons.append('CONCENTRATION_MISSING_COSEGREGATES_WITH_SHORT_HCT_PROTOCOL')
        why = (f'N={len(ids)}, positive={pos}, conditional_negative={len(ids)-pos}; '
               f'один родительский блок {group}, один источник {source}; '
               f'общие неизвестные параметры: {", ".join(missing_keys) or "нет"}. '
               + ('Внутри страты обе метки, но нет независимых повторений этого контраста в других семьях/источниках.' if 0 < pos < len(ids)
                  else 'Внутри страты нет контраста меток; вклад полноты отдельно от семейства/протокола не оценивается.'))
        limitations.append({'stratum_id':digest([source,group,sig]),'pattern_id':sig,'source':source,'group_primary':group,
                            'case_ids':ids,'observations':[data['metadata'][c]['observation_id'] for c in ids],
                            'n_cases':len(ids),'positive':pos,'conditional_negative':len(ids)-pos,
                            'status':'not_identifiable_from_current_cohort','reason_codes':reasons,'specific_reason':why,
                            'needed_contrast':'Независимые семьи/источники с обеими метками и сопоставимыми измеренными условиями/полнотой; адресное восстановление первичных протоколов.'})
    emit(out,'missingness_by_case',rows);emit(out,'missingness_by_group_source',summaries)
    emit(out,'confounding_limitations',limitations)
    return {k:sum(f[flag] for f in data['features'].values()) for k,(flag,_) in PARAMS.items()}


def frozen_value(f, name):
    if name.startswith('missing::'):
        return float(f[name.split('::',1)[1]])
    if '=' in name:
        key,level=name.split('=',1);return float(f[key]==level)
    if name=='sequence_length':return float(len(f['seq_effective']))
    value=f[name]
    return None if value is None else float(value)


def frozen_rules(project,data,out):
    artifacts=read(project/'data/reviews/007/results/model_artifacts.json')
    selected=sorted((x for x in artifacts if x['view']=='full'),key=lambda x:x['fit_id'])
    rows,paths=[],[]
    for art in selected:
        used=sorted({n['feature'] for n in art['nodes'] if not n['is_leaf']})
        rows.append({'fit_id':art['fit_id'],'model':art['model'],'n_train':len(art['train_case_ids']),
                     'split_features':used,'uses_concentration_is_missing':'missing::concentration_is_missing' in used,
                     'n_train_concentration_missing':sum(data['features'][c]['concentration_is_missing'] for c in art['train_case_ids']),
                     'train_case_ids':art['train_case_ids'],'state_sha256':art['state_sha256'],'refitted':False})
        # Inspect training paths only; no new scores, labels or test metrics are evaluated.
        for cid in sorted(art['train_case_ids']):
            node=art['nodes'][0];path=[]
            while not node['is_leaf']:
                value=frozen_value(data['features'][cid],node['feature'])
                if value is not None: value=struct.unpack('f',struct.pack('f',value))[0]
                left=node['missing_go_to_left'] if value is None else node['missingness_only_split'] or value<=node['threshold']
                path.append({'node':node['node'],'feature':node['feature'],'value':value,'direction':'left' if left else 'right'})
                node=art['nodes'][node['left'] if left else node['right']]
            paths.append({'fit_id':art['fit_id'],'model':art['model'],'case_id':cid,'scope':'stored_training_partition_only',
                          'path':path,'leaf_node':node['node']})
    emit(out,'frozen_rule_audit',rows);emit(out,'frozen_training_paths',paths)
    return {model:{'unique_full_fits':sum(r['model']==model for r in rows),
                   'fits_using_concentration_missing':sum(r['model']==model and r['uses_concentration_is_missing'] for r in rows)}
            for model in sorted({r['model'] for r in rows})}


def borderline(data,out):
    rows=[]
    for cid,g in sorted(data['groups'].items()):
        m=data['metadata'][cid]; flags=[]
        if g['short_under_15aa']:flags.append('short_sequence_under_15aa_composition_not_order')
        if g['low_complexity_review_flag']:flags.append('low_complexity_not_universal_negative')
        if g['chimeric_tagged_construct']:flags.append('tagged_raw354_effective367_SP_EX_same_group')
        if g['parent_chch_domain_outside_assay']:flags.append('parent_CHCH_domain_outside_assayed_1_98')
        if g['window_relation']!='arm_observation_window':flags.append(g['window_relation'])
        if flags:
            rows.append({**identity(data,cid),'flags':flags,'window_raw':m['obs_time_raw'],'window_relation':m['window_relation'],
                         'endpoint_metadata_only':m['endpoint_type'],'material_review':m['material_review'],
                         'interpretation_limit':'Окно/endpoint относятся к данной ветви; не универсальная кинетика, не аннотация полного родителя и не перенос на WT/другую химию.',
                         'admission_unchanged':True})
    emit(out,'borderline_registry',rows)


def build(project,out):
    protect(project,out);data=inputs(project);out.mkdir(parents=True,exist_ok=True)
    summary={'stage':'008','cohort_cases':30,'positive':25,'conditional_negative':5,'training_ready':False,
             'model_fit_performed':False,'outer_test_reestimated':False,'audit_scope':'diagnostic_only'}
    summary['representation']=sequence_audit(project,data,out)
    summary['missing_counts']=missingness(data,out)
    summary['frozen_rules']=frozen_rules(project,data,out)
    borderline(data,out)
    from expansion_008 import expansion
    summary['expansion']=expansion(project,data,out)
    dump(out/'summary.json',summary)
    return summary


if __name__=='__main__':
    args=arguments();print(build(args.project,args.out))
