"""Stateless residue composition; no labels, metadata, model or learned transform."""
from collections import Counter
from common_008 import specification

AA = 'ACDEFGHIKLMNPQRSTVWY'
INPUTS = ('seq_raw', 'seq_effective', 'tag_sequence', 'tag_retained', 'n_terminus', 'c_terminus',
          'chem_n_acetylation', 'chem_c_amidation', 'chem_disulfide_C25_C80',
          'chem_his_tag_linker', 'chem_ile_13C_15N', 'chem_phosphomimetic_substitutions')


def composition(seq):
    if seq is None or seq == '':
        return {'length': None, 'canonical_count': None, 'unresolved_count': None,
                'status': 'missing', 'unresolved_positions': [],
                **{f'count_{a}': None for a in AA}, **{f'fraction_{a}': None for a in AA}}
    if not isinstance(seq, str) or any(not ('A' <= a <= 'Z') for a in seq):
        raise ValueError('Expected residue tokens A-Z only; inline chemistry must be curated separately')
    counts = Counter(seq); unknown = [{'position_1based': i + 1, 'symbol': a}
                                     for i, a in enumerate(seq) if a not in AA]
    return {'length': len(seq), 'canonical_count': sum(counts[a] for a in AA),
            'unresolved_count': len(unknown), 'status': 'unresolved_symbols' if unknown else 'complete',
            'unresolved_positions': unknown, **{f'count_{a}': counts[a] for a in AA},
            **{f'fraction_{a}': counts[a] / len(seq) for a in AA}}


def build_descriptor(row):
    if set(row) != set(INPUTS):
        raise ValueError('Descriptor interface accepts only the exact sequence/chemistry allowlist')
    chemistry = {k: row[k] for k in INPUTS if k not in ['seq_raw', 'seq_effective', 'tag_sequence']}
    for k in chemistry:
        if k.startswith('chem_') or k == 'tag_retained':
            if row[k] is not None and type(row[k]) is not bool:
                raise ValueError('Chemistry flags must be Boolean or unknown')
    raw, effective = composition(row['seq_raw']), composition(row['seq_effective'])
    tag = composition(row['tag_sequence'])
    if row['tag_retained'] is True:
        tag_status = ('verified_N_terminal_tag_plus_raw' if row['tag_sequence'] and row['seq_raw']
                      and row['seq_effective'] == row['tag_sequence'] + row['seq_raw']
                      else 'retained_tag_decomposition_unresolved')
    elif row['tag_retained'] is False:
        tag_status = 'reported_not_retained'
    else:
        tag_status = 'tag_status_unknown'
    return {'raw': raw, 'effective': effective, 'tag_only': tag,
            'tag_decomposition_status': tag_status, 'chemistry': chemistry}


def numeric_projection(desc):
    return {f'{view}_{key}': value for view in ['raw', 'effective', 'tag_only']
            for key, value in desc[view].items() if key not in ['status', 'unresolved_positions']}


def population(features):
    specification()
    return {key: build_descriptor({k: row[k] for k in INPUTS}) for key, row in sorted(features.items())}
