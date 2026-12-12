"""Build source-scoped review passports without changing labels or training models."""
import argparse
import collections
from pathlib import Path
from common_012 import ROOT, PACKAGE, read, dump, emit, verify
from graph_012 import build_graph


def gates(row):
    keys = ['source_row_and_label_verified', 'assayed_material_verified',
            'negative_direct_endpoint_verified', 'arm_window_verified',
            'conditions_without_imputation', 'no_overlap_in_both_contours_verified']
    return all(row.get(k) is True for k in keys)


def passport(r, annotation, sources, overlaps):
    pmid = r['source_identifiers'][0]
    suffix = 'unresolved_experimental_series'
    reasons = ['original_source_row_and_label_unverified', 'chemical_form_unresolved',
               'direct_negative_morphology_unverified', 'same_arm_negative_window_unverified']
    if pmid == 'pmid:16537487':
        reasons += ['121_catalogue_vs_91_AmylHex_negative_strings', 'SI_Table1_and_original_series_required']
    elif pmid == 'pmid:10805776':
        reasons += ['Table1_rows_unavailable', 'general_assembly_window_not_assignable']
    elif pmid == 'pmid:8520484':
        reasons += ['full_text_not_retrieved', 'abstract_secondary_structure_endpoint_only']
    if annotation:
        suffix = annotation['branch_suffix']
        reasons = annotation['blocking_reasons']
    node_id = r['source_db'] + ':' + r['record_id']
    links = [o for o in overlaps if o['node_id'] == node_id]
    has_overlap = any(o['known_context_overlap'] for o in links)
    return {'source_identifier': pmid, 'source_db': r['source_db'], 'record_id': r['record_id'],
            'branch_id': pmid + '|' + r['source_db'] + '|' + suffix,
            'branch_id_status': 'review_bucket_not_verified_experimental_arm',
            'sequence': r['sequence'], 'sequence_length': r['sequence_length'],
            'length_stratum': r['length_stratum'], 'seq_effective': None,
            'catalogue_parent_context_only': r['catalogue_parent_accessions_context_only'],
            'source_access_status': sources[pmid]['access'],
            'candidate_experimental_source': annotation['candidate_experimental_source'] if annotation else None,
            'source_row_locator': annotation['source_row'] if annotation else None,
            'source_row_status': annotation['row_status'] if annotation else 'unresolved',
            'source_row_and_label_verified': False,
            'assayed_material': annotation['material_status'] if annotation else 'catalogue_peptide; original chemical form unverified',
            'assayed_material_verified': False,
            'n_terminus': None, 'c_terminus': None, 'modifications': None, 'purity': None,
            'negative_endpoint': annotation['source_negative_endpoint_status'] if annotation else 'not verified for this source row and chemical form',
            'negative_direct_endpoint_verified': False, 'observation_window': None, 'arm_window_verified': False,
            'concentration_value': None, 'concentration_unit': None, 'pH': None,
            'temperature': None, 'buffer_salts': None, 'agitation': None, 'seeding': None,
            'assay_control': None, 'assay_control_status': 'source-level positive examples are not a row-matched control',
            'conditions_without_imputation': True, 'conditions_complete': False,
            'conditions_status': 'unresolved_arm; source context retained separately, no transfer',
            'known_context_overlap': has_overlap, 'group_independence_checked': 'partial_context_graph',
            'no_overlap_in_both_contours_verified': False, 'new_independent_group_count': None,
            'verification_status': 'partially_reviewed_source; DEFER',
            'decision': 'DEFER', 'pilot_admissible': False,
            'graph_category': 'candidate_existing_group_or_bridge_context' if has_overlap else 'defer_incomplete_graph_and_evidence',
            'blocking_reasons': sorted(set(reasons + ['complete_assayed_graph_missing'])),
            'exclusion_review_candidate': pmid == 'pmid:8520484',
            'label_changed': False, 'provenance_transferred_from_graph_or_sequence': False}


def report(summary, batches, sources):
    lines = ['# Этап 012 — первичная проверка трёх очередей', '',
             f"Проверены {summary['records_reviewed']} каталожных строк / {summary['unique_sequence_strings']} уникальных строк последовательностей. "
             'Это не число независимых опытов. Ни один новый опыт не допущен; когорта 30 (25/5) и training_ready=false сохранены.', '',
             '| Очередь | Строк | Уникальных цепей | Результат |', '|---|---:|---:|---|']
    for b in batches:
        lines.append(f"| {b['source_identifier']} | {b['records']} | {b['unique_sequences']} | DEFER; {b['access']} |")
    lines += ['', '## Проверка 16537487', '',
              'Подтверждены 121 пара CPAD ↔ WALTZ-DB и пропущенная в присланной таблице STVIDE '
              '(CPAD_1085 / WDB_STVIDE_1056). Парность каталожных строк не доказывает тождество химии или опыта.',
              'AmylHex — литературная компиляция: в основном тексте 91 отрицательный пептид, в очереди 121. '
              'Не объявляем разницу 30 ложными метками: для этого нужна SI Table1. '
              'STVIIE нельзя объединить в одну химическую ветвь: Table1 источника14691246 различает свободные/защищённые концы '
              'и pH2.6/7.4. Заголовок EM сообщает один месяц, но это пока контекст статьи, не окно всех каталожных строк.',
              'Для девяти последовательностей (18 записей) сохранены названные строки Table1 статьи16537488, '
              'достигнутой по явной ссылке33. Пустая ячейка EM записана как наблюдаемая форма представления, '
              'не как автоматически подтверждённая отрицательная метка. Связка с AmylHex SI, химия и возраст отрицательного EM не установлены. '
              'Сроки10–12/40–45 дней относятся к CR/ThT и не перенесены на EM.', '',
              '## Проверка 10805776', '',
              'Все16 записей относятся по каталожному контексту к tau и не являются новой независимой группой. '
              'В Fig5E найдены VDLSKVTSK и VTSKCGSLGNIHHKPGGG; это CD-панель, не прямое отрицательное EM. '
              'GQVEVSKE (CPAD_1505) конфликтует с GQVEVKSE в подписи. Каталог не исправлен автоматически. '
              'Нужны Table1 с исходными строками, морфология и срок каждой отрицательной ветви. '
              'Общий интервал сборки, время связывания на мембране и окрашивания сетки не подходят.', '',
              '## Проверка 8520484', '',
              'Метаданные восстановлены; доступный abstract посвящён α-спиральности/CD/NMR. '
              'Все12 записей — кандидаты на проверку исключения из отрицательной amyloid_fibrils-очереди. '
              'Итоговое исключение не выполнено: полный текст/таблицы не прочитаны, поэтому отсутствие нужного опыта во всей статье не утверждается.', '',
              '## Совместный граф и его пределы', '',
              f"{summary['graph']['nodes']} узла / {summary['graph']['pairs']} пар: 72 узла010 и270 каталожных записей012. "
              'Сохранены оба контура006, все34 DEFER004 и контроли009/010. Проверены транзитивные связи по известным родителям, '
              'блокам, общим PMID, идентичным строкам и порогам006 по всем optimum для доступных цепей.',
              'Это консервативный граф контекста: каталожная цепь не равна подтверждённому assayed material. '
              'У всех новых записей effective неизвестен. Общий PMID компиляции16537487 соединяет записи как зависимый источник, '
              'но не доказывает общую экспериментальную серию или эволюционную гомологию. '
              'Родительские crosswalk и рёбра не используются для provenance. Число компонент не названо числом независимых групп. '
              'Оставшиеся303 записи из573 ещё не прошли012; глобальная независимость не сертифицирована.', '',
              '## Что требуется дальше', '',
              '1. SI Table1 для16537487 и полные таблицы12456886/14691246: разделить химические формы и исходные серии.',
              '2. SI Tables2/3 и дата отрицательного EM для16537488; сверить девять частичных соответствий.',
              '3. Табличные изображения10805776 и разрешение GQVEVSKE/GQVEVKSE.',
              '4. Полный текст8520484: проверить смысл каталожной отрицательной метки до исключения.', '',
              '## Источники и доступ', '']
    for s in sources:
        lines.append(f"- [{s['source_id']}: {s['title']}]({s['url']}). {s['access']}; {s['locator']}.")
    lines += ['', '## Самопроверка и фиксация', '',
              '003–011,38 прежних файлов кода/конфигурации и21 файл AmyloDB защищены SHA256. '
              'Тесты проверяют популяцию, запрет переноса источников/окон, транзитивность и побайтовую воспроизводимость. '
              'Обучение, модельная оценка, commit/push не выполнялись. Команды: ../FIXATION.md.', '']
    return '\n'.join(lines)


def build(project, out):
    project, out = Path(project).resolve(), Path(out).resolve()
    if out.exists() and any(out.iterdir()):
        raise ValueError('Output must be empty; sealed outputs are immutable')
    for n in range(3, 12):
        if out.is_relative_to(project / f'data/reviews/{n:03}'):
            raise ValueError('Frozen package cannot be an output')
    frozen = verify(project)
    policy = read(ROOT / 'configs/stage012/review_policy.json')
    sources = read(PACKAGE / 'input/sources.json')
    source_map = {s['source_id']: s for s in sources}
    allrecords = read(project / 'data/reviews/011/results/provenance_records.json')
    resolved = [r for r in allrecords if r['provenance_status'] == 'resolved_source_or_assay_link']
    records = sorted([r for r in resolved if len(r['source_identifiers']) == 1 and r['source_identifiers'][0] in policy['source_identifiers']],
                     key=lambda r: (r['source_identifiers'][0], r['source_db'], r['record_id']))
    counts = dict(collections.Counter(r['source_identifiers'][0] for r in records))
    if counts != policy['expected_batch_counts'] or len(records) != policy['expected_records']:
        raise ValueError('Population drift')
    out.mkdir(parents=True, exist_ok=True)
    annotations = {(r['source_db'], r['record_id']): r for r in read(PACKAGE / 'input/row_annotations.json')}
    byid = {(r['source_db'], r['record_id']): r for r in records}
    for key, a in annotations.items():
        if key not in byid or byid[key]['sequence'] != a['expected_sequence']:
            raise ValueError('Annotation key or exact sequence mismatch')
    overlaps, graph = build_graph(project, records, out, policy)
    passports = [passport(r, annotations.get((r['source_db'], r['record_id'])), source_map, overlaps) for r in records]
    if any(gates(r) for r in passports):
        raise ValueError('Unexpected complete admission: separate user review required')
    emit(out, 'record_passports', passports)
    pairs = []
    hexamers = collections.defaultdict(list)
    for r in records:
        if r['source_identifiers'] == ['pmid:16537487']:
            hexamers[r['sequence']].append(r)
    for seq, rows in sorted(hexamers.items()):
        if len(rows) != 2 or {r['source_db'] for r in rows} != {'CPAD', 'WALTZ-DB'}:
            raise ValueError('CPAD/WALTZ pairing mismatch')
        pairs.append({'sequence': seq, 'CPAD': next(r['record_id'] for r in rows if r['source_db'] == 'CPAD'),
                      'WALTZ_DB': next(r['record_id'] for r in rows if r['source_db'] == 'WALTZ-DB'),
                      'pair_basis': 'same explicit source PMID + exact catalogue string; not confirmed experiment deduplication',
                      'missing_from_user_table': seq == 'STVIDE', 'same_experiment_verified': False})
    emit(out, 'paired_catalogue_rows', pairs)
    branches = []
    for bid in sorted({p['branch_id'] for p in passports}):
        rows = [p for p in passports if p['branch_id'] == bid]
        branches.append({'branch_id': bid, 'records': len(rows), 'record_ids': [r['record_id'] for r in rows],
                         'verified_experimental_arm': False, 'status': 'partial_or_unresolved',
                         'required_review': policy['required_review'],
                         'blocking_reasons': sorted({x for r in rows for x in r['blocking_reasons']})})
    emit(out, 'branch_journal', branches)
    batches = [{'source_identifier': pmid, 'records': counts[pmid],
                'unique_sequences': len({r['sequence'] for r in records if r['source_identifiers'] == [pmid]}),
                'access': source_map[pmid]['access'], 'independent_group_count': None, 'decision': 'DEFER'}
               for pmid in policy['source_identifiers']]
    emit(out, 'reviewed_batches', batches)
    emit(out, 'source_access_log', read(PACKAGE / 'input/access_log.json'))
    emit(out, 'source_evidence', sources)
    emit(out, 'publication_queue_status', [dict(b, stage012_status='partially_reviewed' if b['source_identifier'] in counts else 'not_reviewed_in_012')
                                           for b in read(project / 'data/reviews/011/results/publication_batches.json')])
    summary = {'stage': '012', 'records_total_provenance': len(allrecords), 'resolved_queue': len(resolved),
               'records_reviewed': len(records), 'records_not_reviewed': len(resolved) - len(records),
               'unique_sequence_strings': len({r['sequence'] for r in records}), 'paired_hexamers': len(pairs),
               'review_buckets_not_experiments': len(branches), 'partial_row_annotations': len(annotations),
               'decisions': dict(collections.Counter(p['decision'] for p in passports)), 'new_admissions': 0,
               'new_independent_groups_certified': 0, 'training_ready': False, 'model_fit_performed': False,
               'cohort': {'experiments': 30, 'positive': 25, 'conditional_negative': 5}, 'graph': graph,
               'frozen_checks': frozen, 'review_status': 'primary_audit_complete_for_current_access; evidence_gaps_explicit'}
    dump(out / 'summary.json', summary)
    (out / 'report.md').write_text(report(summary, batches, sources))
    verify(project)
    return summary


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--project', type=Path, default=ROOT)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    print(build(args.project, args.out))
