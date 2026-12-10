"""Generate human review tables and a report from stage005 results."""
from collections import defaultdict
from common_005 import CODE_ROOT, arguments, read_json, write_tsv, validate_output


def build(out):
    validate_output(CODE_ROOT, out)
    features = {r['case_id']: r for r in read_json(out / 'features.json')}
    meta = {r['case_id']: r for r in read_json(out / 'metadata.json')}
    labels = {r['case_id']: r for r in read_json(out / 'labels.json')}
    membership = {(r['scenario'], r['case_id']): r['homology_group_id']
                  for r in read_json(out / 'group_membership.json')}
    rows = []
    for cid in sorted(features):
        f, m = features[cid], meta[cid]
        rows.append({'case_id': cid, 'observation_id': m['observation_id'], 'arm_code': m['arm_code'],
                     'label': labels[cid]['label'], 'seq_raw_length': len(f['seq_raw']),
                     'seq_effective_length': len(f['seq_effective']), 'material_class': f['material_class'],
                     'n_terminus': f['n_terminus'], 'c_terminus': f['c_terminus'],
                     'ptm_flags': m['ptm_flags'], 'ptm_status': m['ptm_status'],
                     'concentration': f['concentration_value'], 'concentration_unit': f['concentration_unit'],
                     'ph': f['ph'], 'temperature_c': f['temperature_c'],
                     'temperature_category': f['temperature_category'], 'medium': m['medium_raw'],
                     'agitation': m['agitation_raw'], 'seeding': m['seeding_raw'],
                     'obs_time_raw': m['obs_time_raw'], 'obs_time_type': f['obs_time_type'],
                     'obs_time_min_h': f['obs_time_min_h'], 'obs_time_max_h': f['obs_time_max_h'],
                     'window_relation': m['window_relation'], 'endpoint_type': m['endpoint_type'],
                     'legacy_fold': m['legacy_fold'],
                     'mandatory_parent_family_group': membership[('parent_family_identity_union_1.00', cid)],
                     'mandatory_shared_ig_group': membership[('shared_ig_superfamily_identity_union_1.00', cid)],
                     'final_fold': None})
    write_tsv(out / 'assay_review_005.tsv', rows)
    families = read_json(CODE_ROOT / 'data/reviews/005/input/families.json')
    write_tsv(out / 'family_audit.tsv', [{'parent_key': parent, **family,
              'reference_limitation': family.get('reference_limitation')} for parent, family in sorted(families.items())])
    summary = read_json(out / 'feature_summary.json')
    hs = read_json(out / 'homology_summary.json')
    scan = read_json(out / 'connectivity_summary.json')
    table = ['| Правило семейства | Метрика ≥ | Порог | Компонент | С отрицательными | Компонент пересекают legacy folds |',
             '|---|---|---:|---:|---:|---:|']
    for r in scan:
        if r['sequence_view'] == 'union':
            table.append(f"| {r['family_policy']} | {r['metric']} | {r['threshold']:.2f} | {r['components']} | "
                         f"{r['negative_components']} | {r['legacy_fold_leaking_components']} |")
    groups = ['| Базовая группа родителей | Positive | Conditional negative |', '|---|---:|---:|']
    for r in read_json(out / 'components.json'):
        if r['scenario'] == 'parent_family_identity_union_1.00':
            names = sorted({meta[c]['observation_id'] for c in r['case_ids']})
            groups.append(f"| {'; '.join(names)} | {r['positive']} | {r['conditional_negative']} |")
    report = '''# Amylobert 005 — кодирование условий и проверка связности

Дата: 10 декабря 2026. Этап выполнен как подготовка данных и диагностический анализ;
`training_ready=false`, окончательные folds не назначены, обучение не запускалось.

## Основание и сохранность

В корне предоставлен **PLAN_006.md**, хотя заголовок и текст относятся к этапу 005;
рядом TECHNICAL_005.md. Оба использованы без переименования. Их копии и SHA сохранены
в input/. Пакеты 003/004 и исходная AmyloDB 2026.12.03.graph1 не изменены.
Актуальные решения 004 проверены для всех 63 кандидатов: 29 ADMIT / 34 DEFER,
на входе и выходе **30 опытных ветвей: 25 positive / 5 conditional_negative**.
Ure2 SP и EX имеют отдельные case_id и связаны с одним observation_id/материалом.

## Что закодировано

`results/assay_review_005.tsv` — компактная таблица всех 30 ветвей для ручного просмотра.
`features.json/tsv` — типизированные входы; `labels.json/tsv` — отдельные метки;
`metadata.json/tsv` — родитель, вариант, источники, endpoint и исключённые процедуры.
case_id служит только ключом соединения, не предиктором. В feature_schema.json перечислены
входы; PMID, тексты результата, допуск, legacy fold, homology_group_id и метод регистрации
endpoint не входят в признаки. Матрица содержит последовательности/категории/числа/NULL;
числовой ML-encoder ещё не обучен.

Исходная seq_raw уже содержит подтверждённые в 004 замены/делеции; повторного применения
мутаций нет. seq_effective дополнительно учитывает сохранённый тег. Оба Ure2: 354→367 aa,
MHHHHHHMYPRGN и U-Ile 13C/15N. N-ацетил/C-амид β-LG и дисульфид β2m заданы отдельными
признаками. AT8-3E — фосфомиметические замены, не доказанная фосфорилированная цепь.
Неописанная модификация имеет NULL, а не «отсутствует». Для удалённого SNCA-тега
задано явное false; для неизвестных тегов — NULL. Структурированная химия не претендует
на исчерпывающий состав всех препаратов.

Массовая концентрация и молярная имеют отдельные шкалы, исходные значения и единицы
сохранены. µg/mL→mg/mL и mM→µM — только размерностно корректные преобразования;
масса в молярность не переводится. NaCl не подменяет ионную силу.
Неизвестны pH у **6**, численная температура у **12**, концентрация у **5**,
NaCl у **13**, полная ионная сила у **30** опытов. Пропуски не импутированы.
Компоненты буфера закодированы с количеством/единицей/флагом; отсутствие упоминания
не превращено в нулевую концентрацию. Присутствие компонента и его известная доза различаются.

Окна: **22 точных, 6 диапазонов, 2 приблизительных**. Диапазон не заменён серединой.
Для ZP1 «около двух недель до подготовки TEM grid» остаётся приблизительным описанием;
числа 336/336 из 004 сохранены только в metadata как исходная запись, а точные границы
и точечный числовой признак отсутствуют. Это изменение представления, не исправление 004.
Возраст образца при подготовке структурного материала отдельно отмечен от прямого окна
наблюдения; время окрашивания/grid-preparation и лаг-фаза не используются как длительность.
Ure2 SP: 72 h, 2 mg/mL, unseeded; EX: 96 h, 0.2 mg/mL, 2% w/w extract seeds,
sonication после 48 h. Вращение/перемешивание и вмешательство различаются.
Для β-LG 500 rpm относятся только к первым 48 из 96 h; дальнейшее перемешивание неизвестно.
Концентрации DMSO stock не перенесены в инкубацию, конечная доля HFIP/DMSO не придумана.

## Выравнивание и граф

435 неупорядоченных пар × seq_raw/seq_effective × global/local = **1740 выравниваний**.
Уникальных raw и effective последовательностей по **28**. Python из miniconda3,
установленный Biopython 1.85, BLOSUM62, affine gap open −10 / extend −0.5,
epsilon 1e-6; концевые гэпы глобального выравнивания штрафуются так же.
Identity = одинаковые остатки / все столбцы выравнивания, включая гэпы;
similarity = пары с BLOSUM62 > 0 / те же столбцы. Coverage отдельно для обеих цепей:
число пар «остаток–остаток» / длина соответствующей цепи. Сохранены score,
границы (0-based, end-exclusive), выровненные строки и наличие альтернативного optimum.
Выбор первого optimum детерминирован для Biopython 1.85 и лексикографически
упорядоченных последовательностей; **514/1740** выравниваний имеют более одного optimum.
Это ограничивает интерпретацию пограничных значений: не оценивался диапазон identity
по всем альтернативным optimum. [Документация PairwiseAligner](https://biopython.org/docs/latest/Tutorial/chapter_pairwise.html).

Обязательные связи: один родитель/семейство, одна исходная запись (Ure2 SP/EX),
один исторический строгий блок, идентичная raw/effective последовательность.
В базовом варианте 26 таких рёбер и **15** компонент. Исходные 15 родителей проверены
по замороженным снимкам UniProt с комментариями о семействах и ссылками InterPro/Pfam.
Для SMA запись P06312 используется только как ссылка на семейство IGKV4-1;
её каноническая последовательность не заменяет реконструированную SMA.

Общие между разными родителями идентификаторы найдены только у SMA/β2m:
IPR007110, IPR036179, IPR013783 (Ig-подобный домен/суперсемейство/укладка).
Отдельный `shared_ig_superfamily` объединяет эти группы: **14** обязательных компонент.
Это консервативный сценарий, а не уже утверждённая биологическая единица разбиения.
Аннотации относятся к родителям, не автоматически ко всем фрагментам:
например, CHCH-домен CHCHD10 лежит вне испытываемого участка 1–98.
Отсутствие общей аннотации не доказывает отсутствие дальней родственной связи.
[SMA germline reference](https://www.uniprot.org/uniprotkb/P06312/entry),
[β2-microglobulin](https://www.uniprot.org/uniprotkb/P61769/entry).

Поскольку план не задал численные пороги, выполнена **диагностическая** сетка
0.30/0.50/0.70/0.90/1.00 для identity и similarity, raw/effective/union,
с двумя правилами семейств: **60 сценариев**. Ни один порог не принят как финальный.
Локальные совпадения с identity≥0.8 и покрытием короткой цепи≥0.8 вынесены в проверку,
но не добавляются автоматически в граф; короткий мотив не доказывает гомологию.

Ниже union: ребро достаточно получить на raw или effective. Для данной когорты
состав компонент совпал между raw/effective/union на всей сетке; это проверено по
членству, а не только по количеству компонент.

''' + '\n'.join(table) + '''

Распределение в 15 базовых группах (обязательные связи, без новых пороговых объединений):

''' + '\n'.join(groups) + '''

Полное членство и class counts каждого сценария находятся в group_membership.tsv
и components.tsv; каждое ребро с основанием — в mandatory_edges.tsv/homology_graph.tsv.
`legacy_fold_leaks.tsv` перечисляет конкретные пересечения, а не только их количество.
В варианте Ig-superfamily даже при identity≥1.0 группа SMA+β2m пересекает legacy folds
3 и 4. При низких порогах similarity число компонент уменьшается до 6, а все отрицательные
могут оказаться в одной компоненте. Это чувствительность правил, не новый обучающий split.

## Вопросы научному руководителю перед этапом 006

1. Единица непересекаемости: узкое родительское семейство или также Ig-суперсемейство
   SMA/β2m? Во втором случае прежние folds необходимо пересобрать.
2. Утвердить критерий identity/similarity, минимальное покрытие/длину и работу с
   альтернативными optimum. Например, LQVVR/FQLHVRA имеют global identity 3/7,
   а DSVISLS/TAMLGT — similarity 4/7 при identity 0: высокий процент у коротких
   пептидов нельзя читать как доказанное общее происхождение.
3. Определить протокол оценки при всего трёх исходных группах с отрицательными
   (SMA, hCT, hnRNPA1); пять независимых test-folds с отрицательными в каждом
   невозможны без деления этих групп. Рассмотреть групповой holdout/LOCO и отчёт
   по семействам, не выбирать протокол по максимальной метрике.
4. Сохранить условный смысл меток и наблюдений: неизвестные конечные концентрации
   пяти коротких hCT, pH шести образцов, numeric temperature двенадцати;
   неизвестные agitation/seeding и доли stock-solvent. Решить допустимость этих
   пропусков в пилоте и способ кодирования без переноса условий между статьями.
5. ZP1 approximate grid-age и структурные препараты Osaka/CHCHD10 не приравнивать
   к измеренному kinetic endpoint. Подтвердить, что такое представление времени
   соответствует принятой задаче; тип endpoint оставлен только в metadata.
6. Родительские аннотации не заменяют проверку фактического домена/фрагмента;
   3–7-aa пептиды, низкая сложность hnRNPA1 и химерный Ure2 требуют осторожности.
   Полный список 124 пограничных строк raw/effective: borderline_pairs.tsv.

## Самопроверка и следующий шаг

25 unit/integration тестов: вся популяция, метки, source→arm-связи, последовательности,
единицы/пропуски/окна/химия, компоненты и семейства, положительный и отрицательный
контроли fold guard, выявление реальных legacy-пересечений, отсутствие влияния меток
на группы, отказ на испорченных входах, побайтовая повторяемость всех вычисляемых таблиц.
SHA пакетов 003/004 и исходной базы проверяются до каждого запуска. Это **самопроверка**,
не независимое внешнее рецензирование. Реальные финальные folds отсутствуют:
их проверка обозначена not_applicable; тест корректного группового назначения —
контроль функции проверки, а не заявление о готовом разбиении.

Предлагаемый этап 006: согласовать уровень семейства и пороги/покрытие, затем
зафиксировать групповой протокол оценки и проверить баланс каждого split.
Обучение остаётся отдельным решением после этой проверки. Команды: FIXATION.md.
'''
    (out.parent / 'README.md').write_text(report, encoding='utf-8')


if __name__ == '__main__':
    args = arguments(__doc__)
    build(args.out)
    print('assay_review_005.tsv, family_audit.tsv and README.md generated')
