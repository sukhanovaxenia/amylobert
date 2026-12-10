"""Generate descriptive pilot results without selecting a winning model."""
from collections import Counter
from common_007 import ROOT, arguments, read, protect


def fmt(value):
    return 'NULL' if value is None else f'{value:.3f}'


def build(out):
    protect(ROOT, out)
    summary = read(out / 'run_summary.json')
    aggregate = read(out / 'aggregate_metrics.json')
    rows = ['| Контур | Протокол | Модель / входы | Recall positive | Specificity conditional_negative | BA | ROC-AUC | AP |',
            '|---|---|---|---:|---:|---:|---:|---:|']
    for r in aggregate:
        if r['protocol'] != 'LONGO' and r['view'] in ['full', 'none']:
            rows.append(f"| {r['contour']} | {r['protocol']} | {r['model']} / {r['view']} | " +
                        ' | '.join(fmt(r[k]) for k in ['positive_recall', 'conditional_negative_specificity',
                                                       'balanced_accuracy', 'roc_auc', 'average_precision']) + ' |')
    ablation = ['| Контур | Протокол | Входы | BA, stump | BA, shallow tree |', '|---|---|---|---:|---:|']
    index = {(r['contour'], r['protocol'], r['model'], r['view']): r for r in aggregate}
    for contour in ['group_primary', 'group_conservative_ig']:
        for protocol in ['LOGO', 'GroupKFold']:
            for view in ['chemistry_sequence', 'conditions', 'missing_only', 'values_without_explicit_missing_flags']:
                ablation.append(f"| {contour} | {protocol} | {view} | " +
                                ' | '.join(fmt(index[(contour, protocol, model, view)]['balanced_accuracy'])
                                           for model in ['stump_rule', 'shallow_tree']) + ' |')
    uses = Counter((r['model'], r['feature']) for r in read(out / 'training_feature_usage.json')
                   if r['view'] == 'full' and r['used_in_tree'])
    text = f'''# Amylobert 007 — первый модельный pipeline

10 декабря 2026. **Полные модели первого пилота не превзошли постоянный ответ
positive по balanced accuracy**: 0.40–0.48 против 0.50 на LOGO/GroupKFold обоих
контуров. В LOGO не распознан ни один из пяти conditional_negative; в основном
GroupKFold распознан hnRNPA1, в консервативном — ни один. Параметры по результатам
test не менялись, победитель не выбран. Вывод ограничен этим набором дескрипторов,
этими простыми моделями и 30 опытами; универсальная предсказуемость амилоидогенеза
не оценивалась. `training_ready=false`.

## Зафиксированная архитектура

Конфигурация и SHA записаны **до первого реального прогона**:
configs/stage007/pipeline.json и input/pre_run_lock.json. Используется только
матрица/схема 005 и неизменённые 45 внешних разбиений 006.

- constant_positive: фиксированный ответ positive и score=1 — контроль дисбаланса,
  без подгонки по данным и без попытки выдать score за калиброванную вероятность.
- stump_rule: одно обучаемое пороговое правило, DecisionTreeClassifier max_depth=1.
- shallow_tree: тот же алгоритм и те же входы, max_depth=2 — компактный нелинейный контроль.
- Оба дерева: min_samples_leaf=3, ccp_alpha=0.01, criterion=gini, random_state=7,
  class_weight=None. Решение positive при p≥0.5. Гиперпараметры, порог и калибровка
  не подбирались. Вложенная CV здесь не нужна; включение тюнинга в эту реализацию
  вызывает отказ, пока не реализована групповая inner-CV исключительно внутри train.

В исходном сообщении есть и запрет импутации, и условное разрешение train-only
импьютера. Выбран вариант **без импутации вообще**: установленный scikit-learn 1.9.0
поддерживает NaN в этих деревьях. Скейлера и импьютера нет. Пакеты не устанавливались.
[Поддержка NaN в деревьях](https://scikit-learn.org/stable/modules/tree.html#missing-values-support).

Компактная проекция содержит {summary['raw_compact_descriptors']} исходных дескрипторов:
длину seq_effective; N/C-концы; дисульфид β2m, изотопную метку Ile и фосфомиметик;
pH, температуру, раздельные mass/molar концентрации, NaCl, нижнюю/верхнюю границы
окна, agitation rpm, тип окна, режим затравки и перемешивания. Caps отражены
терминальными состояниями, сохранённый тег — N-концом и длиной цепи.
Аминокислотный порядок в этом пилоте не моделируется. Полный состав буфера
и все поля 005 в этот компактный набор не включены; список исключений не менялся
после оценки. Исходная матрица остаётся полной и неизменной.

Проверка сжатия признаков обнаружила две пары с одинаковыми модельными входами
и противоположными метками: DFNKF/DANKA (5 aa) и DFNK/FNKF (4 aa). Они перечислены
в feature_signature_collisions.tsv. Длина не различает аминокислотный состав/порядок,
поэтому данная проекция принципиально не может одновременно правильно разделить
все эти случаи. Это ограничение заранее выбранного baseline, не основание
перестраивать признаки по просмотренному test; исходные sequence005 сохранены.

Явные missing-флаги берутся из 005. Для mass/molar не придуман отдельный флаг,
который объявлял бы неактивную единичную шкалу неизвестной концентрацией:
используется исходный concentration_is_missing. Категории unknown/range/approximate
не заменяются числом. Отсутствующие численные значения остаются NaN.
Категориальные уровни one-hot обучаются **только на outer train**;
невиданный уровень test даёт нулевой категориальный блок и отдельную запись
в unseen_categorical_levels. Это код категории, не заполнение отсутствующей
температуры/концентрации нулём. Numeric пропуски сохраняются.

После one-hot полный вход имеет **46–52 столбца** в зависимости от train-словаря,
включая явные missing-флаги. Даже такая проекция велика относительно 30 опытов;
ограничение глубины уменьшает сложность дерева, но не устраняет риск переобучения
при выборе среди многих признаков. Именно поэтому результат остаётся пилотным.
case_id, оба group_id, legacy_fold, PMID, источник, результат и endpoint
служат только ключами/metadata/аудитом и не передаются классификатору.

## Полнота и разделение оценки

Выполнены {summary['logical_evaluations']} логических оценок: 45 сплитов ×
(constant_positive + две модели × пять наборов признаков). Это **не независимые
495 экспериментов**. Совпадающие train-наборы используют один и тот же fit:
{summary['trained_tree_fits']} обученных деревьев и 24 записи постоянного контроля.
Сохранены {summary['prediction_rows']} прогнозов, 495 строк метрик сплитов,
704 строки метрик удержанных групп и 66 отдельных агрегатов.

LOGO/GroupKFold дают 30 OOF-прогнозов строго внутри каждого contour/protocol/model/view.
LONGO покрывает 9 опытов primary и 12 conservative; эти выборки не приравниваются
к полной когорте и не объединяются с LOGO. LONGO повторяет соответствующие LOGO-fits,
что явно видно по fit_id/split_equivalence_id. Оба Ure2 остаются в одном разделе
каждого сплита. Внешний test не использован при fit словаря, дерева или порога.

Для одноклассового test ROC-AUC, PR-AUC, average_precision и balanced_accuracy
равны **NULL с причиной single_class_test_set**, а не 0. Выводятся применимые recall
positive или specificity conditional_negative и квантили score. PR-AUC определена
как трапецеидальная площадь precision-recall curve; **AP рассчитывается отдельно**
как ступенчатая average precision. Эти определения не смешиваются.
У постоянного positive-контроля на полной когорте AP=25/30≈0.833,
PR-AUC≈0.917, BA=0.5: высокий PR-показатель сам по себе здесь не означает полезного
распознавания отрицательных. [Определение AP](https://scikit-learn.org/stable/modules/generated/sklearn.metrics.average_precision_score.html).

## Основные OOF-результаты

''' + '\n'.join(rows) + '''

## Условия, химия и пропуски

Каждый набор прогнан заново на тех же сплитах и с теми же фиксированными параметрами.
chemistry_sequence/conditions включают только свои значения и свои missing-флаги;
missing_only — только явные флаги 005. values_without_explicit_missing_flags
убирает бинарные индикаторы, но NaN и unknown всё ещё несут информацию о доступности
параметров: это не полностью «свободная от пропусков» модель.

''' + '\n'.join(ablation) + f'''

В полном варианте concentration_is_missing использован в
**{uses[('stump_rule', 'missing::concentration_is_missing')]}/24** уникальных stump-fits и
**{uses[('shallow_tree', 'missing::concentration_is_missing')]}/24** shallow-tree-fits.
Сами fit-наборы пересекаются; это частота использования алгоритмом, не число
независимых подтверждений. Пять опытов с неизвестной конечной концентрацией
относятся к коротким hCT; их метки включают и positive, и conditional_negative.
Такой признак отражает структуру доступных описаний опыта и семейственную
систематику данных; его нельзя объявлять законом сборки фибрилл.

missing_only даёт BA=0.5 и specificity=0 на полных OOF-выборках: при пороге 0.5
он предсказывает всем positive. Это не полезное улучшение относительно постоянного
контроля. Train impurity importance в training_feature_usage.tsv дана только как
описание использованных правил; при коррелирующих признаках и малом n она не
является причинной оценкой. Все абляции сохранены, отбор лучшей по test не выполнен.

У chemistry_sequence есть единичное превышение контроля: BA=0.54 в primary
GroupKFold у обеих моделей. Оно не повторяется в conservative GroupKFold (0.44)
или LOGO (0.46 в обоих контурах). Эта абляция не объявляется победителем по одному
просмотренному test-результату.

## Ошибки, контуры и пограничные препараты

Все три отрицательные группы разобраны в negative_group_errors.tsv и
held_out_group_metrics.tsv. Для полных моделей:

- hCT: DANKA, DFN, FNKF ошибочно positive во всех LOGO/LONGO и GroupKFold обоих контуров.
- SMA neutral: ошибочно positive, включая консервативное удержание SMA+β2m.
- hnRNPA1: правильно conditional_negative только в primary GroupKFold (score=0.4),
  но score=1.0 в LOGO и conservative GroupKFold. Результат зависит от состава train.

Переход primary→conservative GroupKFold меняет два классификационных решения
полной модели и уменьшает BA 0.48→0.40; в LOGO решения совпадают (BA=0.42),
хотя некоторые scores меняются. Перегруппировка меняет и состав остальных folds;
эту разницу нельзя приписать изолированному биологическому эффекту Ig-суперсемейства.
Пять логических primary-сплитов пересекают более широкий Ig-контур (2 LOGO,
2 GroupKFold, 1 LONGO); флаг сохранён у каждого прогноза. Утечки активного
group_id нет. Conservative не пересекается по обоим определениям групп.

В borderline_case_predictions.tsv сохранены все соответствующие прогнозы:
ZP1 approximate grid-age, структурные Osaka/CHCHD10, короткие цепи, низкосложный
hnRNPA1 и Ure2 с тегом. Например, полная shallow-tree в primary LOGO ошибается
на обоих ZP1 (score≈0.429) и двух OVA-пептидах; Osaka имеет пограничный score=0.5.
Эти наблюдения не используются для последующей подгонки порога. Endpoint и
родительские доменные аннотации в модель не добавлены.

## Самопроверка и готовность

18 тестов 007 проверяют все fit-границы, train-only словари, NaN и единицы,
запрещённые признаки, отказ при включении неподдерживаемого тюнинга, метрики
одноклассовых тестов, независимый пересчёт ROC/PR/AP, кэш совпадающих сплитов,
портативное воспроизведение каждого прогноза из JSON-дерева и повторяемость всех
результатов. Изменение только test-значений/меток не меняет fitted state;
изменение train-меток — меняет (отрицательный контроль). Это самопроверка,
не независимое внешнее рецензирование. Журнал: test-results.txt.

Пакеты 003–006, их SHA и база неизменны. Исторический README 006 сохранён в
input/README_before_007.md: его строка старого PROJECT_SHA256SUMS проверяется
по снимку, остальной код — по исходным путям; манифест 006 не переписан.

Pipeline технически собран и проверен; первый групповой обучающий прогон выполнен.
**training_ready остаётся false**: устойчивой полезности относительно контроля
в этом пилоте не показано, отрицательные представлены только тремя группами,
вероятности не калиброваны. Финальная модель на всех 30 не обучалась, модель
для применения не выбрана. Следующее научное решение — план расширения
независимых отрицательных групп/сопоставленных условий и внешней проверки;
не подгонять текущие правила к уже просмотренному outer test.

Команды локального архива и Git-фиксации: FIXATION.md. Commit/push не выполнялись.
'''
    (out.parent / 'README.md').write_text(text, encoding='utf-8')


if __name__ == '__main__':
    args = arguments(__doc__); build(args.out); print('007 report generated')
