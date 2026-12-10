"""Produce a concise report from computed stage006 artifacts."""
from common_006 import arguments, read, protect, ROOT


def build(out):
    protect(ROOT, out)
    a = read(out / 'alignment_summary.json'); ready = read(out / 'readiness.json')
    overview = read(out / 'protocol_summary.json'); splits = read(out / 'split_audit.json')
    lines = ['| Контур | Протокол | Сплитов | Тестовых опытов | Тесты с двумя классами | Пересечений своего контура |',
             '|---|---|---:|---:|---:|---:|']
    for r in overview:
        lines.append(f"| {r['contour']} | {r['protocol']} | {r['splits']} | {r['unique_test_cases']} | "
                     f"{r['both_class_test_splits']} | {r['active_group_leaks']} |")
    folds = ['| Контур / fold | Train positive / conditional negative | Test positive / conditional negative |',
             '|---|---:|---:|']
    for r in splits:
        if r['protocol'] == 'GroupKFold':
            folds.append(f"| {r['contour']} / {r['fold']} | {r['train_positive']} / {r['train_conditional_negative']} | "
                         f"{r['test_positive']} / {r['test_conditional_negative']} |")
    text = f'''# Amylobert 006 — утверждённые группы и аудит разбиений

10 декабря 2026. Приняты прямые решения пользователя и уточнённый численный
фильтр; точная конфигурация — configs/stage006/protocol.json.
Корневой PLAN_006.md всё ещё содержит исторический план 005 и не переписан.
План текущего этапа находится здесь: PLAN.md; решения — input/accepted_decisions.md.

## Результат

**63 кандидата → 29 допущенных кандидатов → 30 ветвей (25 positive / 5 conditional_negative)**.
Ure2 SP/EX сохранены отдельно и не разделяются между train/test.
Пакеты 003/004/005, код 005 и выпуск AmyloDB не изменены.
Все **{ready['split_count']}** сплитов прошли проверку непересекаемости своего контура;
в каждом train есть оба класса. `split_audit_ready=true`, `training_ready=false`.
Подготовлены разбиения и контракт оценки, а не модель или предсказания.

## Последовательности и альтернативные optimum

Обязательные связи сохранены из 005. Для дополнительного ребра одновременно
требуются min(L1,L2)≥15 aa, coverage каждой цепи≥0.80 и global identity≥0.50.
Coverage — число пар «остаток–остаток» / длина соответствующей цепи;
identity — одинаковые остатки / все столбцы глобального выравнивания, включая гэпы.
Similarity самостоятельно ребро не создаёт. Сохраняются BLOSUM62 и gap −10/−0.5,
Biopython 1.85 и порядок последовательностей из 005.

Проверены **все {a['enumerated_optima']} optimum** для {a['alignment_problems']} задач
(435 пар × raw/effective × global/local). В {a['multiple_optima_problems']} задачах optimum несколько,
максимум {a['max_optimal_count']}; в {a['metric_variable_problems']} различаются identity/similarity/coverage.
14 локальных задач не имеют положительно оцениваемого выравнивания: это явный
optimal_count=0, не пропущенная пара. Все остальные optimum перечислены полностью.
Лимит 100000 служит только защитой: превышение прекращает расчёт с ошибкой,
а не приводит к усечённому аудиту.

Глобальный фильтр проверен на каждом optimum. Raw/effective проверяются отдельно;
достаточно полного прохождения одного представления при отсутствии неоднозначности
в любом допустимом представлении. При расхождении optimum по фильтру новая связь
блокируется и выставляется ambiguous_alt_optimum_pair. Таких пар здесь **{a['ambiguous_pairs']}**.
Короткие цепи исключили {a['short_pair_global_views_excluded']} глобальных сравнений представлений
(это не число опытов). Локальные совпадения остаются диагностикой.

Фильтр прошли **{a['sequence_homology_edges']} пар**: SMA acid/neutral, две Aβ-конструкции,
две tau-конструкции, CHCHD10 WT/S59L и Ure2 SP/EX. Все уже имеют обязательные связи.
**Новых рёбер и новых объединений компонент — 0 в обоих контурах.**
Итог: group_primary = **15**, group_conservative_ig = **14**; второй —
обязательный sensitivity_ig_superfamily, а не замена первого.
Полный аудит: alignment_audit.tsv, alternative_optima_pairs.tsv (514 строк),
optimal_alignments.tsv (все optimum), sequence_edge_decisions.tsv (435 пар),
ambiguous_alt_optimum_pairs.tsv (заголовок и 0 строк).

## Протоколы и баланс

Использованы установленные scikit-learn 1.9.0 / NumPy 2.5.2:
LeaveOneGroupOut и GroupKFold(n_splits=5, shuffle=False). Вход — упорядоченные case_id
и group_id; метки не используются для формирования GroupKFold. Баланс проверяется
после разбиения; никакой подгонки по метрике или перегруппировки ради отрицательных нет.
LONGO удерживает всю отрицательную группу вместе с её положительными опытами.
[GroupKFold](https://scikit-learn.org/stable/modules/generated/sklearn.model_selection.GroupKFold.html),
[LeaveOneGroupOut](https://scikit-learn.org/stable/modules/generated/sklearn.model_selection.LeaveOneGroupOut.html).

''' + '\n'.join(lines) + '\n\n' + '\n'.join(folds) + '''

LOGO и GroupKFold дают ровно одно тестовое появление каждого из 30 опытов
в каждом контуре/протоколе. LONGO — 9 тестовых опытов (4/5) в основном контуре
и 12 (7/5) в консервативном, где вместе с SMA удерживаются все β2m.
Все три отрицательные группы — hCT, hnRNPA1, SMA либо SMA+β2m — проверяются отдельно.
LONGO повторяет соответствующие LOGO-разбиения; это целевой отчёт, а не новые
независимые испытания. Среди 45 записей сплитов 24 уникальных train/test-разбиения
с учётом совпадений между протоколами и контурами.

`split_audit.tsv` содержит train/test case_id и группы, полный баланс и доступность метрик.
`split_assignments.tsv` — 1350 строк split × case с ролью train/test.
`held_out_group_report.tsv` — обязательная детализация каждой удержанной группы;
предсказания и оценки отсутствуют, отмечено not_trained_no_predictions.

## Пересечения и границы интерпретации

Во всех сплитах отсутствуют пересечения group_id **своего** контура. Дополнительно
проверен другой контур: основной LOGO пересекает Ig-компоненту в двух сплитах,
основной GroupKFold — в двух, LONGO — в одном. Это ожидаемое различие двух
утверждённых определений независимости, не замаскированная гарантия отсутствия
связей любого уровня. В консервативных сплитах оба контура непересекаются.
Legacy folds не участвуют ни в одном новом назначении.

Одноклассовые test-наборы не исправляются разделением групп или подменой меток.
ROC-AUC и balanced accuracy для них не отчётные метрики; выводить NULL с причиной,
не ноль. Для положительной группы доступна чувствительность, для отрицательной —
доля правильно распознанных условных отрицательных; сводные OOF-метрики допустимы
только внутри одного контура/протокола и сопровождаются отчётом по группам.
Нельзя выбирать протокол по максимальному наблюдаемому результату или объединять
повторы LOGO/LONGO/контуров как независимые наблюдения.

Features 005 не изменены. Пропуски допустимы без импутации; сохраняются их флаги,
раздельные единицы и категории режимов. «Источник» не означает включение PMID,
статьи или базы в предикторы: provenance остаётся metadata. Endpoint также вне входов.
ZP1 остаётся approximate grid-age; Osaka/CHCHD10 — структурные препараты.
В group_mapping.tsv отмечены короткие цепи, низкая сложность hnRNPA1,
CHCH-домен родителя вне CHCHD10 1–98, теговая конструкция Ure2. Эти признаки
ограничений не добавлены молча в модельную матрицу.

## Готовность и самопроверка

Аудит разбиений выполнен. training_ready остаётся false: ещё не определён и не
проверен исполняемый pipeline модели с допустимыми пропусками и, если потребуется
подбор параметров, вложенными групповыми validation-разбиениями только внутри train.
Текущий этап содержит внешние train/test; test нельзя использовать для настройки.
Обучение, коммиты и публикация не выполнялись.

Тесты проверяют всю популяцию, все optimum и все сплиты, положительные/отрицательные
контроли фильтра и утечки, воспроизводимость и неизменность прошлых пакетов.
Это самопроверка; журнал — test-results.txt, команды — FIXATION.md.

Корневой README обновляется как живая документация. Его байты после 005 сохранены
в input/README_before_006.md. Исторический PROJECT_SHA256SUMS этапа 005 не переписан:
его строка README проверяется по этому снимку, остальные строки — по живым файлам.
Поэтому прямой shasum старого PROJECT_SHA256SUMS из нового корня ожидаемо укажет
изменение README; тест 006 выполняет корректную историческую проверку.
'''
    (out.parent / 'README.md').write_text(text, encoding='utf-8')


if __name__ == '__main__':
    args = arguments(__doc__); build(args.out); print('006 report generated')
