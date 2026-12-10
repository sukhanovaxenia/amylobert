"""Encode reviewed arms without imputation or outcome/provenance input columns."""
from collections import Counter
from common_005 import (CODE_ROOT, arguments, load_selected, number, read_json,
                        write_json, write_tsv, validate_output)

MATERIAL = {'synthetic_or_mature_peptide': 'peptide',
            'domain_or_protein_fragment': 'domain_or_fragment', 'protein': 'full_length_protein'}
MOLAR_TO_UM = {'µM': 1.0, 'mM': 1000.0, 'M': 1_000_000.0}
MASS_TO_MGML = {'µg/mL': 0.001, 'mg/mL': 1.0}
COMPOUNDS = ['nacl', 'phosphate', 'tris', 'tris_hcl', 'mops', 'aebsf', 'tcep',
             'heparin', 'dtt', 'protease_inhibitors', 'hcl', 'tht']
MODS = ['n_acetylation', 'c_amidation', 'disulfide_C25_C80', 'his_tag_linker',
        'ile_13C_15N', 'phosphomimetic_substitutions']


def concentration(value, unit):
    if value is None:
        return {'concentration_value': None, 'concentration_unit': unit or None,
                'concentration_dimension': 'unknown', 'concentration_mass_mg_ml': None,
                'concentration_molar_um': None, 'concentration_is_missing': True}
    if unit not in MOLAR_TO_UM and unit not in MASS_TO_MGML:
        raise ValueError(f'Unknown concentration unit: {unit}')
    return {'concentration_value': value, 'concentration_unit': unit,
            'concentration_dimension': 'mass_per_volume' if unit in MASS_TO_MGML else 'molar',
            'concentration_mass_mg_ml': value * MASS_TO_MGML[unit] if unit in MASS_TO_MGML else None,
            'concentration_molar_um': value * MOLAR_TO_UM[unit] if unit in MOLAR_TO_UM else None,
            'concentration_is_missing': False}


def window(kind, low, high):
    kind = {'reported_range': 'range'}.get(kind, kind)
    low, high = number(low), number(high)
    if kind not in ('exact', 'range', 'approximate', 'qualitative', 'unknown'):
        raise ValueError(f'Unknown window type: {kind}')
    if kind == 'exact' and (low is None or high != low):
        raise ValueError('Exact window must have equal, known bounds')
    if kind == 'range' and (low is None or high is None or low > high):
        raise ValueError('Invalid range')
    return {'obs_time_type': kind,
            'obs_time_min_h': low if kind in ('exact', 'range') else None,
            'obs_time_max_h': high if kind in ('exact', 'range') else None,
            'obs_time_exact_h': low if kind == 'exact' else None,
            'obs_time_numeric_is_missing': kind not in ('exact', 'range'),
            'obs_time_is_missing': kind == 'unknown'}


def encode(selected, curation):
    if set(curation) != {r['arm']['case_id'] for r in selected}:
        raise ValueError('Curation must cover exactly the selected arms')
    features, metadata, labels = [], [], []
    for row in selected:
        a, m, d, g = (row[k] for k in ('arm', 'material', 'admission', 'grouping'))
        cid = a['case_id']; c = curation[cid]
        if (c['observation_id'], c['arm_code']) != (a['observation_id'], a['arm_code']):
            raise ValueError('Curation linked to the wrong arm')
        raw, effective = m['source_sequence'], m['assayed_sequence']
        if not raw or not effective or set(raw + effective) - set('ACDEFGHIKLMNPQRSTVWY'):
            raise ValueError('Missing or noncanonical selected sequence')
        # Stage004 already applied substitutions/deletions: never apply them again.
        if effective != m['sequence_prefix'] + raw:
            raise ValueError('Unexpected effective-sequence derivation')
        f = {'case_id': cid, 'seq_raw': raw, 'seq_effective': effective,
             'material_class': MATERIAL[m['material_form']],
             'n_terminus': c['n_terminus'], 'c_terminus': c['c_terminus'],
             'n_terminus_is_missing': c['n_terminus'] == 'unknown',
             'c_terminus_is_missing': c['c_terminus'] == 'unknown',
             'tag_sequence': m['sequence_prefix'] or None,
             'tag_retained': True if m['sequence_prefix'] else False if
                             a['observation_id'] == 'SNCA-41-140-minor-S12' else None}
        for mod in MODS:
            # Unknown is not evidence that a modification is absent.
            f['chem_' + mod] = True if mod in c['ptm_flags'] else None
            f['chem_' + mod + '_is_missing'] = mod not in c['ptm_flags']
        f.update(concentration(number(a['concentration']), a['concentration_unit']))
        for name, source in [('ph', 'ph'), ('temperature_c', 'temperature_c')]:
            f[name] = number(a[source]); f[name + '_is_missing'] = f[name] is None
        f['temperature_category'] = c['temperature_category']
        f['water_reported'] = c['water_reported']
        f['mica_surface'] = c['mica_surface']
        f['anionic_cofactor_present'] = (False if a['observation_id'] == '8TTL-AT8-3E'
                                        else True if a['observation_id'] == '6QJQ-2N3R' else None)
        comp = {v['name']: v for v in c['components']}
        if len(comp) != len(c['components']) or set(comp) - set(COMPOUNDS):
            raise ValueError('Duplicate or unsupported recipe component')
        for name in COMPOUNDS:
            item = comp.get(name, {})
            value, unit = item.get('value'), item.get('unit')
            # Presence and amount are distinct. Missing amount never becomes zero.
            f[name + '_present'] = True if name in comp else None
            f[name + '_value'] = value; f[name + '_unit'] = unit
            f[name + '_is_missing'] = value is None
        nacl = comp.get('nacl', {})
        f['nacl_mm'] = (nacl['value'] * MOLAR_TO_UM[nacl['unit']] / 1000
                        if nacl.get('value') is not None else None)
        f['ionic_strength_mm'] = None; f['ionic_strength_is_missing'] = True
        f['stock_solvent'] = c['stock_solvent']
        f['stock_solvent_is_missing'] = c['stock_solvent'] == 'unknown'
        f['final_stock_solvent_fraction'] = c['stock_final_fraction']
        f['final_stock_solvent_fraction_is_missing'] = c['stock_final_fraction'] is None
        for key in ['agitation_category', 'agitation_rpm', 'agitation_duration_h',
                    'seeding_category', 'seed_percent', 'seed_percent_basis', 'sonication_time_h']:
            f[key] = c[key]
        f['agitation_is_missing'] = c['agitation_category'] == 'unknown'
        f['agitation_rpm_is_missing'] = c['agitation_rpm'] is None
        f['seeding_is_missing'] = c['seeding_category'] == 'unknown'
        f.update(window(a['window_kind'], a['window_min_h'], a['window_max_h']))
        metadata.append({'case_id': cid, 'observation_id': a['observation_id'],
                         'arm_code': a['arm_code'], 'material_id': a['material_id'],
                         'parent_keys': read_json_string(g['parent_keys']),
                         'source': g['source_key'], 'pmid': g['reviewed_pmid'],
                         'legacy_strict_block': g['strict_block'], 'legacy_fold': g['legacy_fold'],
                         'sequence_status': m['sequence_status'],
                         'variant': m['review_variant'] or m['source_variant'] or None,
                         'sequence_interval': m['interval'], 'ptm_flags': c['ptm_flags'],
                         'ptm_status': 'recorded_modifications_nonexhaustive' if c['ptm_flags']
                                       else 'unknown_not_confirmed_unmodified',
                         'chemistry_evidence': m['chemical_state_note'],
                         'material_review': m['material_review'],
                         'buffer_components': c['components'],
                         'buffer_status': 'partially_reported' if a['medium_or_material'] else 'unknown',
                         'medium_raw': a['medium_or_material'] or None,
                         'agitation_raw': a['agitation'] or None, 'seeding_raw': a['seeding'] or None,
                         'intervention_raw': a['intervention'] or None,
                         'obs_time_raw': c['obs_time_raw'], 'window_relation': c['window_relation'],
                         'source_window_kind': a['window_kind'],
                         'source_window_min_h': number(a['window_min_h']),
                         'source_window_max_h': number(a['window_max_h']),
                         'window_matches_arm': True, 'endpoint_type': c['endpoint_type'],
                         'endpoint_locator': a['endpoint_locator'],
                         'excluded_procedures': d['source_separate_procedure'],
                         'source_outcome_evidence': d['source_observation_evidence'],
                         'admission_status': a['decision'],
                         'encoding_basis': c['evidence_basis']})
        features.append(f)
        labels.append({'case_id': cid, 'model_label': int(a['model_label']),
                       'label': 'positive' if a['model_label'] == '1' else 'conditional_negative'})
    return features, metadata, labels


def read_json_string(text):
    import json
    return json.loads(text)


def build(project, out):
    validate_output(project, out)
    selected = load_selected(project)
    curation = read_json(CODE_ROOT / 'data/reviews/005/input/curation.json')
    features, metadata, labels = encode(selected, curation)
    for name, rows in [('features', features), ('metadata', metadata), ('labels', labels)]:
        write_json(out / (name + '.json'), rows)
        write_tsv(out / (name + '.tsv'), rows)
    schema = {'row_key': 'case_id', 'row_key_is_predictor': False,
              'feature_columns': [k for k in features[0] if k != 'case_id'],
              'missing_json': None, 'missing_tsv': 'empty cell', 'imputation': 'none',
              'unit_conversion': 'within mass/volume or molar dimension only; no molecular weight conversion',
              'excluded': ['label', 'outcome', 'pmid', 'source', 'admission_status',
                           'legacy_fold', 'homology_group_id', 'endpoint_type', 'raw narrative'],
              'numeric_matrix_ready': False,
              'note': 'Typed sequence/categorical/numeric inputs; no trained encoder or fitted preprocessing.'}
    write_json(out / 'feature_schema.json', schema)
    summary = {'candidate_count': 63, 'admitted_candidates': 29, 'assay_count': len(features),
               'label_counts': dict(Counter(r['label'] for r in labels)),
               'material_counts': dict(Counter(r['material_class'] for r in features)),
               'window_counts': dict(Counter(r['obs_time_type'] for r in features)),
               'missing': {k: sum(r[k] is None for r in features) for k in
                           ['ph', 'temperature_c', 'concentration_value', 'nacl_mm', 'ionic_strength_mm']},
               'training_ready': False, 'folds_assigned': False}
    write_json(out / 'feature_summary.json', summary)
    return summary


if __name__ == '__main__':
    args = arguments(__doc__)
    print(build(args.project, args.out))
