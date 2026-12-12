"""Conservative catalogue-context graph; it never certifies assayed chemistry."""
import collections
import itertools
import sys
from common_cycle2 import read, emit, ROOT


def components(ids, edges):
    parents = {x: x for x in ids}
    def find(x):
        while parents[x] != x:
            parents[x] = parents[parents[x]]
            x = parents[x]
        return x
    for a, b in edges:
        a, b = find(a), find(b)
        parents[max(a, b)] = min(a, b)
    groups = collections.defaultdict(list)
    for x in sorted(ids):
        groups[find(x)].append(x)
    return sorted(groups.values())


def seq_audit(a, b, rule, ac, enumerate_optima):
    """Audit raw and effective independently; missing chemistry stays missing."""
    rows = []
    for view in ['raw', 'effective']:
        sa, sb = a.get('seq_' + view), b.get('seq_' + view)
        row = {'view': view, 'pass': None, 'ambiguous': None, 'optima': None}
        if not sa or not sb:
            row['status'] = 'unresolved_sequence_view'
        elif set(sa + sb) - set('ACDEFGHIKLMNPQRSTVWY'):
            row['status'] = 'unresolved_symbols'
        elif min(len(sa), len(sb)) < rule['min_seq_len']:
            row.update(status='short_chain_alignment_excluded', **{'pass': False, 'ambiguous': False, 'optima': 0})
        else:
            opts = enumerate_optima(sa, sb, 'global', ac, rule)
            passes = [o['identity'] >= rule['min_global_identity'] and
                      min(o['coverage_a'], o['coverage_b']) >= rule['min_coverage_both'] for o in opts]
            if not opts:
                raise ValueError('No optimal alignment')
            row.update(status='all_optima_checked', **{'pass': all(passes), 'ambiguous': any(passes) and not all(passes), 'optima': len(opts)})
            for m in ['identity', 'coverage_a', 'coverage_b']:
                row[m + '_min'] = min(o[m] for o in opts)
                row[m + '_max'] = max(o[m] for o in opts)
        rows.append(row)
    ambiguous = any(r['ambiguous'] is True for r in rows)
    return {'views': rows, 'ambiguous_alt_optimum_pair': ambiguous,
            'diagnostic_sequence_edge': not ambiguous and any(r['pass'] is True for r in rows),
            'complete_sequence_audit': all(r['pass'] is not None for r in rows)}


def build_graph(project, records, out, policy):
    nodes = {r['node_id']: dict(r) for r in read(project / 'data/reviews/012/results/joint_nodes.json')}
    groups = {r['case_id']: r for r in read(project / 'data/reviews/006/results/group_mapping.json')}
    oldpairs = {(r['a'], r['b']): r for r in read(project / 'data/reviews/012/results/joint_pair_audit.json')}
    for r in records:
        parents = (r['catalogue_parent_accessions_context_only'] or '').split(';')
        parents = ['uniprot:' + p.strip().split('-')[0] for p in parents if p.strip()]
        nid = r['source_db'] + ':' + r['record_id']
        nodes[nid] = {'node_id': nid, 'role': 'catalogue_candidate012_cycle2', 'parents': parents,
                      'family_keys': [], 'pmids': [r['source_pmid']], 'blocks': [],
                      'seq_raw': r['sequence'], 'seq_effective': r.get('seq_effective'), 'reference_sequence': None,
                      'sequence_basis': 'effective_from_explicit_chemistry' if r.get('seq_effective') else 'catalogue_string_not_verified_assayed_chemistry',
                      'parent_basis': 'frozen011_context_only; isoform_suffix_collapsed_for_dependency',
                      'provenance_transferred_from_graph': False}
    sys.path.insert(0, str(project / 'scripts/stage006'))
    from alignments_006 import all_optima
    ac = read(project / 'configs/stage005/homology.json')
    cache = {}
    def cached_optima(sa, sb, mode, ac, rule):
        key = sa, sb
        if key not in cache:
            cache[key] = all_optima(sa, sb, mode, ac, rule)
        return cache[key]
    pairs = []
    for a, b in itertools.combinations(sorted(nodes), 2):
        na, nb = nodes[a], nodes[b]
        if (a, b) in oldpairs:
            pairs.append(oldpairs[a, b])
            continue
        reasons = []
        for field in ['parents', 'family_keys', 'pmids', 'blocks']:
            common = sorted(set(na[field]) & set(nb[field]))
            if common:
                reasons.append({'rule': 'shared_' + field + '_context', 'values': common})
        identical = any(na.get('seq_' + v) and na.get('seq_' + v) == nb.get('seq_' + v) for v in ['raw', 'effective'])
        if identical:
            reasons.append({'rule': 'identical_known_string_context', 'values': []})
        d = seq_audit(na, nb, policy['sequence_rule'], ac, cached_optima)
        if d['diagnostic_sequence_edge']:
            reasons.append({'rule': 'catalogue_raw_or_known_effective_filter006_all_optima', 'values': []})
        pairs.append({'a': a, 'b': b, 'reasons': reasons, 'known_context_edge': bool(reasons),
                      'sequence_audit': d['views'], 'ambiguous_alt_optimum_pair': d['ambiguous_alt_optimum_pair'],
                      'complete_sequence_audit': d['complete_sequence_audit']})
    comps, overlaps, paths = [], [], []
    new_ids = {r['source_db'] + ':' + r['record_id'] for r in records}
    for contour in ['group_primary', 'group_conservative_ig']:
        edges = [(p['a'], p['b']) for p in pairs if p['known_context_edge']]
        edges += [(a, b) for a, b in itertools.combinations(sorted(groups), 2) if groups[a][contour] == groups[b][contour]]
        adjacency = {x: set() for x in nodes}
        for a, b in edges:
            adjacency[a].add(b); adjacency[b].add(a)
        reached = {x: [x] for x in sorted(groups)}
        pending = collections.deque(sorted(groups))
        while pending:
            current = pending.popleft()
            for nxt in sorted(adjacency[current]):
                if nxt not in reached:
                    reached[nxt] = [nxt] + reached[current]
                    pending.append(nxt)
        reasons = {tuple(sorted((p['a'], p['b']))): p['reasons'] for p in pairs if p['known_context_edge']}
        for nid in sorted(nodes):
            if nodes[nid]['role'] in ['catalogue_candidate012', 'catalogue_candidate012_cycle2']:
                path = reached.get(nid)
                path_reasons = [reasons.get(tuple(sorted((a, b))), [{'rule': 'frozen006_group_constraint'}]) for a, b in zip(path or [], (path or [])[1:])]
                paths.append({'node_id': nid, 'contour': contour, 'cycle': 2 if nid in new_ids else 1,
                              'context_path_to_development': path, 'edge_reasons': path_reasons,
                              'provenance_transferred': False, 'independence_certified': False})
        for i, members in enumerate(components(nodes, edges)):
            olds = sorted(set(members) & set(groups))
            group_ids = sorted({groups[x][contour] for x in olds})
            comps.append({'contour': contour, 'component_index': i, 'members': members,
                          'old_cases': olds, 'old_group_ids': group_ids, 'independence_certified': False})
            for nid in members:
                if nodes[nid]['role'] in ['catalogue_candidate012', 'catalogue_candidate012_cycle2']:
                    overlaps.append({'node_id': nid, 'cycle': 2 if nid in new_ids else 1, 'contour': contour, 'old_cases': olds, 'old_group_ids': group_ids,
                                     'known_context_overlap': bool(olds), 'no_overlap_certified': False,
                                     'assayed_graph_complete': False,
                                     'interpretation': 'Conservative dependency only; shared compilation/parent context is not experimental homology or provenance'})
    emit(out, 'context_path_witnesses', paths)
    emit(out, 'joint_nodes', list(nodes.values()))
    emit(out, 'joint_pair_audit', pairs)
    emit(out, 'joint_components', comps)
    emit(out, 'joint_overlap_audit', overlaps)
    return overlaps, {'nodes': len(nodes), 'pairs': len(pairs), 'candidate_nodes': len(records),
                      'known_context_components': dict(collections.Counter(c['contour'] for c in comps)),
                      'candidate_overlap_rows_by_contour': dict(collections.Counter(r['contour'] for r in overlaps if r['known_context_overlap'] and r['cycle'] == 2)),
                      'all573_overlap_rows_by_contour': dict(collections.Counter(r['contour'] for r in overlaps if r['known_context_overlap'])),
                      'new_alignment_problems': len(cache), 'ambiguous_pairs': sum(p['ambiguous_alt_optimum_pair'] is True for p in pairs),
                      'independence_certified': False, 'complete_assayed_graph': False}
