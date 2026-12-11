"""Reproducible source-passport and joint-graph audit; no training or cohort edits."""
import argparse
import csv
import hashlib
import itertools
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PACKAGE = ROOT / 'data/reviews/009'


def read(path):
    return json.loads(Path(path).read_text())


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump(path, obj):
    Path(path).write_text(json.dumps(obj, ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False) + '\n')


def tsv(path):
    with Path(path).open() as stream:
        return list(csv.DictReader(stream, delimiter='\t'))


def emit(out, name, rows, columns=None):
    dump(out / (name + '.json'), rows)
    columns = columns or list(rows[0])
    with (out / (name + '.tsv')).open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k: '' if v is None else json.dumps(v, ensure_ascii=False, sort_keys=True)
                             if isinstance(v, (list, dict, bool)) else v for k, v in row.items()})


def verify(project):
    project = Path(project)
    base = read(PACKAGE / 'input/baseline.json')
    for rel, expected in {**base['frozen_review_files_sha256'], **base['old_code_sha256']}.items():
        if sha(project / rel) != expected:
            raise ValueError('Frozen input changed: ' + rel)
    release = project.parent / 'amylodb/data/releases/amylodb-2026.12.03.graph1'
    for rel, expected in base['release_sha256'].items():
        if sha(release / rel) != expected:
            raise ValueError('Release changed: ' + rel)
    if sha(PACKAGE / 'input/README_before_009.md') != base['readme_before_009_sha256']:
        raise ValueError('Historical README008 snapshot changed')
    for line in (project / 'data/reviews/008/PROJECT_SHA256SUMS').read_text().splitlines():
        expected, rel = line.split('  ', 1)
        path = PACKAGE / 'input/README_before_009.md' if rel == 'README.md' else project / rel
        if sha(path) != expected:
            raise ValueError('Historical manifest008 mismatch: ' + rel)
    manifest = PACKAGE / 'SHA256SUMS'
    if manifest.exists():
        for line in manifest.read_text().splitlines():
            expected, rel = line.split('  ', 1)
            if sha(PACKAGE / rel) != expected:
                raise ValueError('Sealed009 package changed: ' + rel)
    policy = read(ROOT / 'configs/stage009/review_policy.json')
    old = read(project / 'configs/stage006/protocol.json')
    if any(old[k] != v for k, v in policy['sequence_rule'].items()):
        raise ValueError('Sequence rule differs from approved006')
    return {'frozen_review_files': len(base['frozen_review_files_sha256']),
            'old_code_files': len(base['old_code_sha256']), 'release_files': len(base['release_sha256'])}


def sequence_decision(a, b, rule, alignment_config, enumerate_optima):
    """Use exactly006 global all-optima criteria, never fill missing sequence views."""
    views = []
    for view in ['raw', 'effective']:
        sa, sb = a.get('seq_' + view), b.get('seq_' + view)
        if not sa or not sb:
            views.append({'view': view, 'status': 'unresolved_sequence', 'passes': None,
                          'ambiguous': None, 'optima': None})
            continue
        if set(sa + sb) - set('ACDEFGHIKLMNPQRSTVWY'):
            views.append({'view': view, 'status': 'unresolved_symbols', 'passes': None,
                          'ambiguous': None, 'optima': None})
            continue
        if min(len(sa), len(sb)) < rule['min_seq_len']:
            views.append({'view': view, 'status': 'short_chain_alignment_excluded', 'passes': False,
                          'ambiguous': False, 'optima': 0})
            continue
        opts = enumerate_optima(sa, sb, 'global', alignment_config, rule)
        passes = [o['identity'] >= rule['min_global_identity'] and
                  min(o['coverage_a'], o['coverage_b']) >= rule['min_coverage_both'] for o in opts]
        if not opts:
            raise ValueError('No optimal alignment')
        views.append({'view': view, 'status': 'all_optima_checked', 'passes': all(passes),
                      'ambiguous': any(passes) and not all(passes), 'optima': len(opts)})
    unresolved = any(v['passes'] is None for v in views)
    ambiguous = any(v['ambiguous'] is True for v in views)
    edge = None if unresolved else not ambiguous and any(v['passes'] for v in views)
    # Exact-string links are mandatory separately, including short strings.
    identical = any(a.get('seq_' + v) and a.get('seq_' + v) == b.get('seq_' + v) for v in ['raw', 'effective'])
    return {'sequence_homology_edge': edge, 'identical_sequence_edge': bool(identical),
            'ambiguous_alt_optimum_pair': None if unresolved else ambiguous, 'views': views}


def components(nodes, edges):
    parent = {n: n for n in nodes}
    def find(n):
        while parent[n] != n:
            parent[n] = parent[parent[n]]; n = parent[n]
        return n
    for e in edges:
        a, b = find(e['a']), find(e['b'])
        if a != b:
            parent[max(a, b)] = min(a, b)
    sets = {}
    for n in sorted(nodes):
        sets.setdefault(find(n), []).append(n)
    return [sets[k] for k in sorted(sets)]


def relations(a, b):
    reasons = []
    for field, reason in [('parent_keys', 'shared_parent'), ('family_keys', 'shared_named_parent_family'),
                          ('pmids', 'same_experimental_article'), ('strict_blocks', 'same_strict_block')]:
        if set(a.get(field, [])) & set(b.get(field, [])):
            reasons.append(reason)
    return reasons


def admission(p):
    fields = p['fields']
    gates = {k: fields[k]['value'] is True for k in
             ['negative_direct_endpoint', 'same_arm_verified', 'window_linked_to_arm']}
    gates['observation_time_resolved'] = isinstance(fields['obs_time_h']['value'], (int, float)) and fields['obs_time_h']['value'] > 0
    gates['primary_full_text_available'] = next(s for s in read(PACKAGE / 'input/sources.json') if s['source_id'] == p['source_id'])['full_text_verified']
    gates['defined_sequence_material'] = p['material_resolved_for_single_sequence'] and bool(p['seq_raw']) and bool(p['seq_effective'])
    return {'candidate_id': p['candidate_id'], 'decision': 'ELIGIBLE_FOR_REVIEW' if all(gates.values()) else 'DEFER',
            'gates': gates, 'missing_for_admission': p['missing_for_admission']}


def build(project, out):
    project, out = Path(project), Path(out)
    checked = verify(project)
    if any(out.resolve().is_relative_to((project / f'data/reviews/{s:03}').resolve()) for s in range(3, 10)) or out.resolve().is_relative_to((project.parent / 'amylodb').resolve()):
        raise ValueError('Use a new local output directory; sealed packages cannot be overwritten')
    out.mkdir(parents=True, exist_ok=True)
    if any(out.iterdir()):
        raise ValueError('Output directory must be empty')
    features = {x['case_id']: x for x in read(project / 'data/reviews/005/results/features.json')}
    metadata = {x['case_id']: x for x in read(project / 'data/reviews/005/results/metadata.json')}
    labels = read(project / 'data/reviews/005/results/labels.json')
    groups = {x['case_id']: x for x in read(project / 'data/reviews/006/results/group_mapping.json')}
    if len(features) != 30 or set(features) != set(metadata) or set(groups) != set(features) or len(labels) != 30 or sum(x['model_label'] for x in labels) != 25:
        raise ValueError('Cohort mismatch')
    passports = read(PACKAGE / 'input/passports.json')
    policy = read(ROOT / 'configs/stage009/review_policy.json')
    if sorted(x['candidate_id'] for x in passports) != sorted(policy['candidate_ids']):
        raise ValueError('Candidate mismatch')
    nodes = {}
    for cid, m in metadata.items():
        nodes[cid] = {'node_id': cid, 'role': 'development', 'parent_keys': m['parent_keys'],
                      'family_keys': ['beta_lactoglobulin'] if 'uniprot:P02754' in m['parent_keys'] else [],
                      'pmids': [m['pmid']] if m['pmid'] else [], 'strict_blocks': [m['legacy_strict_block']] if m['legacy_strict_block'] else [],
                      'seq_raw': features[cid]['seq_raw'], 'seq_effective': features[cid]['seq_effective']}
    for p in passports:
        sb = p['source_id'] == 'SB2016'
        nodes[p['candidate_id']] = {'node_id': p['candidate_id'], 'role': 'candidate',
            'parent_keys': [], 'family_keys': ['stem_bromelain'] if sb else ['alpha_s1_casein', 'alpha_s2_casein'],
            'pmids': ['27259642' if sb else '26112282'], 'strict_blocks': [],
            'seq_raw': p['seq_raw'], 'seq_effective': p['seq_effective']}
    direct_ids = sorted(nodes)
    pair_rows = []
    old_decisions = read(project / 'data/reviews/006/results/sequence_edge_decisions.json')
    if len(old_decisions) != 435:
        raise ValueError('Missing old pair decisions')
    old_index = {tuple(sorted([x['case_a'], x['case_b']])): x for x in old_decisions}
    def forbidden(*args):
        raise ValueError('Unresolved real candidates must never trigger guessed alignments')
    for a, b in itertools.combinations(direct_ids, 2):
        if a in features and b in features:
            d = old_index[(a, b)]
            decision = {'sequence_homology_edge': d['sequence_homology_edge'], 'identical_sequence_edge': any(features[a]['seq_' + v] and features[a]['seq_' + v] == features[b]['seq_' + v] for v in ['raw', 'effective']),
                        'ambiguous_alt_optimum_pair': d['ambiguous_alt_optimum_pair'], 'views': 'frozen006_all_optima'}
            basis = 'frozen006_verified_sha'
        else:
            decision = sequence_decision(nodes[a], nodes[b], policy['sequence_rule'], {}, forbidden)
            basis = 'new_pair_unresolved_assayed_sequences'
        pair_rows.append({'a': a, 'b': b, 'relation_reasons': relations(nodes[a], nodes[b]), 'basis': basis, **decision})
    for c in read(PACKAGE / 'input/context_nodes.json'):
        nodes[c['node_id']] = {'node_id': c['node_id'], 'role': 'context_not_admitted', 'parent_keys': [],
            'family_keys': c['family_keys'], 'pmids': [c['source_pmid']], 'strict_blocks': [], 'seq_raw': None, 'seq_effective': None}
    edges, graph_rows, candidate_graph = [], [], []
    for contour in ['group_primary', 'group_conservative_ig']:
        base_count = len({g[contour] for g in groups.values()})
        if base_count != (15 if contour == 'group_primary' else 14):
            raise ValueError('Unexpected base components')
        ce = []
        for a, b in itertools.combinations(sorted(nodes), 2):
            reasons = relations(nodes[a], nodes[b])
            if a in groups and b in groups and groups[a][contour] == groups[b][contour]:
                reasons.append('frozen006_mandatory_component')
            d = old_index.get((a, b))
            if d and d['sequence_homology_edge']:
                reasons.append('frozen006_all_optima_sequence_edge')
            if a in direct_ids and b in direct_ids:
                if any(nodes[a].get('seq_' + v) and nodes[a]['seq_' + v] == nodes[b].get('seq_' + v) for v in ['raw', 'effective']):
                    reasons.append('identical_sequence')
            if reasons:
                ce.append({'a': a, 'b': b, 'reasons': sorted(reasons)})
        edges.extend([{'contour': contour, **e} for e in ce])
        for scope, ids in [('direct_32', direct_ids), ('with_experimental_context_36', sorted(nodes))]:
            comps = components(ids, [e for e in ce if e['a'] in ids and e['b'] in ids])
            graph_rows.append({'contour': contour, 'scope': scope, 'nodes': len(ids), 'known_edge_components': len(comps),
                               'components': comps, 'independence_certified': False, 'unresolved_new_pairs': 61})
            for p in passports:
                c = next(c for c in comps if p['candidate_id'] in c)
                old = [n for n in c if n in features]
                candidate_graph.append({'candidate_id': p['candidate_id'], 'contour': contour, 'scope': scope,
                    'component_members': c, 'old_cases_reached': old, 'old_group_ids_reached': sorted({groups[n][contour] for n in old}),
                    'no_old_component_overlap': False if old else None,
                    'status': 'old_component_overlap_via_experimental_context' if old else 'not_certified_missing_assayed_sequences'})
    release = project.parent / 'amylodb/data/releases/amylodb-2026.12.03.graph1'
    records = tsv(release / 'records.tsv'); assays = tsv(release / 'assays.tsv')
    related = [r for r in records if any(k in r.get('protein_name', '').lower() for k in ['casein', 'bromelain'])]
    linked = []
    for r in related:
        linked.append({k: r.get(k) for k in ['record_id', 'protein_name', 'uniprot_id', 'organism', 'pmid', 'sequence_coverage_status']} |
            {'sequence_length': len(r.get('sequence', '')), 'assigned_to_candidate': False,
             'reason': 'parent/context record; not an assay-linked sequence for the candidate'})
    target_ids = policy['candidate_ids'] + ['027:SB-pH10']
    graph = read(release / 'graph.json'); related_ids = {r['record_id'] for r in related}
    base_edges = [e for e in graph['edges'] if e['source'] in related_ids or e['target'] in related_ids]
    overlap = {f: [r for r in tsv(release / f) if r.get('observation_id') in target_ids]
               for f in ['observation_sequences.tsv', 'fibril_conditions.tsv']}
    dump(out / 'release_lookup.json', {'records_scanned': len(records), 'assays_scanned': len(assays), 'assays': [r for r in assays if r['observation_id'] in target_ids],
         'linked_tables': overlap, 'graph_stats': graph['stats'], 'related_record_edges': base_edges,
         'graph_edge_usage': 'Raw co_mention/interaction/belongs_to edges are provenance, not automatic assay grouping; use only verified parent/block/article relations above.'})
    emit(out, 'related_records', linked)
    emit(out, 'pair_audit', pair_rows)
    emit(out, 'graph_edges', edges)
    emit(out, 'components', graph_rows)
    emit(out, 'candidate_independence', candidate_graph)
    emit(out, 'decisions', [admission(p) for p in passports])
    emit(out, 'passport_fields', [{'candidate_id': p['candidate_id'], 'field': k, **v} for p in passports for k, v in sorted(p['fields'].items())])
    dump(out / 'nodes.json', list(nodes.values()))
    summary = {'stage': '009', 'cohort_n': 30, 'positive': 25, 'conditional_negative': 5,
        'candidates_reviewed': 2, 'new_admissions': 0, 'new_independent_groups_certified': 0,
        'training_ready': False, 'model_fit_performed': False, 'old_pair_decisions_reused': 435,
        'new_pairs': 61, 'new_sequence_views_unresolved': 122, 'joint_direct_pairs': len(pair_rows),
        'known_components': [{k: g[k] for k in ['contour', 'scope', 'known_edge_components']} for g in graph_rows],
        'source_access': {'SB2016': 'abstract_only', 'CASEIN2015': 'author_uploaded_full_text'},
        'self_check_not_independent_review': True, 'frozen_checks': checked}
    dump(out / 'summary.json', summary)
    report(out, summary)
    return summary


def report(out, summary):
    text = '''# Этап 009 — проверка двух отрицательных кандидатов

Самопроверка; не независимое ревью. Оба кандидата остаются **DEFER**.
Когорта 30 (25/5), группы 15/14 и training_ready=false сохранены.
Новых независимых отрицательных групп подтверждено **0**. Обучение не проводилось.

## SB-pH2

Источник: Zaman et al., 2016, PMID27259642,
[abstract](https://pubmed.ncbi.nlm.nih.gov/27259642/),
[DOI](https://doi.org/10.1016/j.ijbiomac.2016.05.107).
SB — стеблевой бромелайн Ananas comosus. Abstract сообщает отсутствие фибрилляции
при pH2, сравнивает с положительной pH10-ветвью и перечисляет методы исследования.
Полный текст не получен: отрицательная морфология именно pH2, срок, температура,
концентрации и состав препарата **не проверены**. Параметры другой статьи/ветви
не перенесены. Нужны Methods и соответствующий рисунок/легенда с временем.

## alpha-caseins-acid

Источник: Pan & Zhong, 2015, PMID26112282,
[DOI](https://doi.org/10.1039/C5SM01037C),
[авторский полный текст](https://www.researchgate.net/publication/278795322_Amyloid-like_fibrils_formed_from_intrinsically_disordered_caseins_physicochemical_and_nanomechanical_properties).

| Проверка | Факт и локатор |
|---|---|
| Материал | Бычья смесь αs1/αs2; Sigma, без дополнительной очистки; кислотный гидролиз. С.5899–5900,5902. |
| Endpoint/окно | TEM: частицы/агрегаты без фибрилл через 24h; Fig4, с.5900; TEM, с.5903. |
| Условия | 10mg/mL, вода, pH2, 90°C; 1M HCl — титрант. С.5902. |
| Контроль | β-, κ-казеин и β-LG образуют фибриллы в той же TEM-серии; Fig4. |
| Ограничения | Гидролизат не имеет одной установленной последовательности; доли компонентов/фрагменты/PTM не разрешены. |

48h относится к общей серии, не к отрицательному TEM-окну. Глицерин — внешняя
баня; 300rpm — настройка нагревательной мешалки, agitation образца не установлен.
Разведение 100× — подготовка TEM. Seeding, поддержание pH и количественный предел
обнаружения не установлены. Авторское описание TEM проверено, изображения
независимо не пересчитывались; отрицательный вывод ограничен этим препаратом/окном.

Прямой отрицательный endpoint подтверждён для смеси. Перенос его на отдельную
αs1- или αs2-цепь нарушил бы единицу анализа. Для sequence-пилота нужен отдельный
опыт с определённым материалом; изменение контракта на смеси требует решения Ксении.

## Совместный граф и транзитивность

Граф содержит 30 прежних опытов и двух кандидатов; отдельный расширенный граф
добавляет четыре контекстные ветви (SB-pH10 и три TEM-контроля казеиновой статьи).
Контекстные узлы не получают допуска или обучающих меток.

Для всех 435 старых пар использован проверенный по SHA результат all-optima006.
Для 60 пар кандидат–когорта и одной пары кандидат–кандидат обе последовательностные
проекции неизвестны: **122 невычислимых проверки**, а не 122 отрицательных результата.
Ни в observation_sequences.tsv, ни в fibril_conditions.tsv нет строк этих кандидатов.
Родительские записи базы не заменяют assayed sequence; AP00004 имеет
region_length_mismatch. Sequence-фильтр006 сохранён; выдуманные цепи не выравнивались.

В прямом графе известных рёбер: 17 компонент primary / 16 conservative.
Это не подтверждение двух новых независимых групп — неизвестные связи не исключены.
В расширенном графе: 16 / 15 компонент. Есть явный путь:

**alpha-caseins-acid → общий эксперимент PMID26112282 → β-LG TEM-контроль
→ тот же именованный родительский белок/семейство β-lactoglobulin
→ текущий β-LG11–20 (P02754, PMID35480736).**

Это зависимость через экспериментальный блок и родителя, не утверждение гомологии
казеина и β-LG. Контрольному β-LG не приписаны конкретная изоформа, вид или accession;
связь установлена на уровне однозначного имени родительского белка/семейства.
При принятом запрете общих статей/семейств эта ветвь не считается новой внешней группой.
Если для будущего дизайна будет предложен другой уровень блокирования статьи,
его нужно явно согласовать; текущий результат автоматически не пересматривать.
SB-pH2 связан с SB-pH10, но старой компоненты по известным связям не достигает;
из-за отсутствия assayed sequences независимость SB остаётся **непроверенной**.

Консервативный Ig-контур унаследован из006; новые кандидаты к Ig не отнесены.
Оба контура рассчитаны отдельно с транзитивным замыканием. Сырые co_mention и
interaction из graph.json не превращаются в рёбра гомологии; журнал соответствий
и родительские записи сохранены в release_lookup.json и related_records.tsv.

## Что требуется для решения

- SB: полный первоисточник с кислой морфологической ветвью, временем, условиями,
  идентичностью реагента/последовательностью. До этого DEFER.
- α-caseins: сохранить подтверждённое отрицательное свидетельство на уровне
  смеси/гидролизата отдельно от sequence-пилота; DEFER в текущий пилот.
  Нужны определённый материал и отдельное решение о единице анализа; этот опыт
  не закрывает дефицит независимых внешних отрицательных групп.

Все NULL и их основания доступны в passport_fields.tsv, подробные недостающие
сведения — decisions.json, списки компонент и мосты — candidate_independence.tsv.
'''
    (out / 'report.md').write_text(text)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project', type=Path, default=ROOT)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(build(args.project, args.out), ensure_ascii=False))
