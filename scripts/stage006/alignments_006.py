"""Exhaustive optimal-alignment audit with the user-approved sequence edge filter."""
from collections import defaultdict
from Bio import Align
from Bio.Align import substitution_matrices
from common_006 import ROOT, arguments, read, dump, emit, inputs, protect


def aligned_metrics(alignment, seq_a, seq_b, swapped, matrix):
    ga, gb = str(alignment[0]), str(alignment[1])
    ca, cb = alignment.coordinates[0], alignment.coordinates[1]
    if swapped:
        ga, gb, ca, cb = gb, ga, cb, ca
    pairs = [(a, b) for a, b in zip(ga, gb) if a != '-' and b != '-']
    width = len(ga)
    return {'identity': sum(a == b for a, b in pairs) / width,
            'similarity': sum(matrix[a, b] > 0 for a, b in pairs) / width,
            'coverage_a': len(pairs) / len(seq_a), 'coverage_b': len(pairs) / len(seq_b),
            'paired_residues': len(pairs), 'alignment_columns': width,
            'score': float(alignment.score), 'aligned_a': ga, 'aligned_b': gb,
            'start_a': int(ca[0]), 'end_a': int(ca[-1]),
            'start_b': int(cb[0]), 'end_b': int(cb[-1])}


def threshold_pass(metrics, config):
    return (metrics['identity'] >= config['min_global_identity'] and
            metrics['coverage_a'] >= config['min_coverage_both'] and
            metrics['coverage_b'] >= config['min_coverage_both'])


def all_optima(seq_a, seq_b, mode, alignment_config, config):
    matrix = substitution_matrices.load(alignment_config['substitution_matrix'])
    aligner = Align.PairwiseAligner()
    aligner.mode = mode; aligner.substitution_matrix = matrix
    aligner.open_gap_score = alignment_config['gap_open']
    aligner.extend_gap_score = alignment_config['gap_extend']; aligner.epsilon = 1e-6
    swapped = seq_b < seq_a
    target, query = (seq_b, seq_a) if swapped else (seq_a, seq_b)
    alignments = aligner.align(target, query)
    try:
        count = len(alignments)
    except OverflowError as error:
        raise ValueError('Optimal alignment count overflow; refusing a partial audit') from error
    if count > config['enumeration_safety_cap']:
        raise ValueError('Optimal alignment cap exceeded; refusing a partial audit')
    rows = [aligned_metrics(a, seq_a, seq_b, swapped, matrix) for a in alignments]
    if len(rows) != count:
        raise ValueError('Incomplete optimum enumeration')
    return rows


def combine_views(rows):
    if len(rows) != 2 or {r['sequence_view'] for r in rows} != {'raw', 'effective'}:
        raise ValueError('Both sequence views are required')
    ambiguous = any(r['ambiguous_alt_optimum_pair'] for r in rows)
    return {'sequence_homology_edge': not ambiguous and any(r['all_optima_pass_filter'] for r in rows),
            'ambiguous_alt_optimum_pair': ambiguous,
            'passing_views': [r['sequence_view'] for r in rows if r['all_optima_pass_filter']]}


def build(project, out):
    protect(project, out); data = inputs(project)
    config = read(ROOT / 'configs/stage006/protocol.json')
    ac = read(project / 'configs/stage005/homology.json')
    detailed, audit = [], []
    for original in data['pairwise']:
        a, b, view, mode = (original[k] for k in ['case_a', 'case_b', 'sequence_view', 'mode'])
        sa, sb = data['features'][a]['seq_' + view], data['features'][b]['seq_' + view]
        opts = all_optima(sa, sb, mode, ac, config)
        length_ok = min(len(sa), len(sb)) >= config['min_seq_len']
        passes = [threshold_pass(m, config) for m in opts]
        row = {'case_a': a, 'case_b': b, 'sequence_view': view, 'mode': mode,
               'length_a': len(sa), 'length_b': len(sb), 'length_filter_pass': length_ok,
               'optimal_count': len(opts), 'enumeration_complete': True,
               'threshold_passing_optima': sum(passes),
               'all_optima_pass_filter': bool(opts) and all(passes) and length_ok and mode == 'global',
               'ambiguous_alt_optimum_pair': length_ok and mode == 'global' and any(passes) and not all(passes)}
        for metric in ['identity', 'similarity', 'coverage_a', 'coverage_b', 'paired_residues', 'alignment_columns']:
            values = [o[metric] for o in opts]
            row[metric + '_min'] = min(values) if values else None
            row[metric + '_max'] = max(values) if values else None
        row['metrics_vary'] = any(row[m + '_min'] != row[m + '_max']
                                 for m in ['identity', 'similarity', 'coverage_a', 'coverage_b'])
        if bool(len(opts) > 1) != original['multiple_optima']:
            raise ValueError('Optimum count disagrees with stage005')
        if opts:
            for key in ['identity', 'similarity', 'coverage_a', 'coverage_b', 'score', 'aligned_a', 'aligned_b']:
                if opts[0][key] != original[key]:
                    raise ValueError(f'First optimum differs from stage005: {key}')
        detailed.extend([{'case_a': a, 'case_b': b, 'sequence_view': view, 'mode': mode,
                          'optimum_index': i, **metrics, 'joint_threshold_pass': passes[i]}
                         for i, metrics in enumerate(opts)])
        audit.append(row)
    by_pair = defaultdict(list)
    for row in audit:
        if row['mode'] == 'global':
            by_pair[(row['case_a'], row['case_b'])].append(row)
    decisions = [{'case_a': a, 'case_b': b, **combine_views(rows)} for (a, b), rows in sorted(by_pair.items())]
    emit(out, 'optimal_alignments', detailed)
    emit(out, 'alignment_audit', audit)
    emit(out, 'alternative_optima_pairs', [r for r in audit if r['optimal_count'] > 1])
    emit(out, 'sequence_edge_decisions', decisions)
    ambiguous = [r for r in decisions if r['ambiguous_alt_optimum_pair']]
    emit(out, 'ambiguous_alt_optimum_pairs', ambiguous, list(decisions[0]))
    summary = {'alignment_problems': len(audit), 'enumerated_optima': len(detailed),
               'multiple_optima_problems': sum(r['optimal_count'] > 1 for r in audit),
               'max_optimal_count': max(r['optimal_count'] for r in audit),
               'metric_variable_problems': sum(r['metrics_vary'] for r in audit),
               'sequence_homology_edges': sum(r['sequence_homology_edge'] for r in decisions),
               'ambiguous_pairs': len(ambiguous), 'all_optima_enumerated': True,
               'short_pair_global_views_excluded': sum(r['mode'] == 'global' and not r['length_filter_pass'] for r in audit)}
    dump(out / 'alignment_summary.json', summary)
    return summary


if __name__ == '__main__':
    args = arguments(__doc__); print(build(args.project, args.out))
