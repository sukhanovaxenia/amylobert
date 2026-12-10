# amylobert

Пилот предсказывает экспериментально зарегистрированные amyloid_fibrils для
конкретного материала in vitro, при известных условиях и в заданном окне наблюдения.
Принят контракт 002; источник — замороженная AmyloDB 2026.12.03.graph1.

**После 007: 63 кандидата → 29 допущенных кандидатов → 30 опытных ветвей**
(25 positive / 5 conditional_negative). Данные и решения 003–006 неизменны,
обе ветви Ure2 сохранены отдельно. Основной контур содержит 15 групп,
консервативный Ig-контур 14; внешние разбиения — из 006.

## Результат первого модельного прогона

Построены простое пороговое правило (дерево глубины 1), нелинейный контроль
(глубина 2) и постоянный positive-контроль. Параметры, порог 0.5 и пять наборов
входов зафиксированы до расчёта метрик; тюнинга/калибровки не было.
Численные NaN поддерживаются нативно, импутации нет; категориальные словари
обучаются только на train. Массовые и молярные концентрации разделены.

Выполнены 45 внешних сплитов ×11 вариантов =495 логических оценок,
240 уникальных обученных деревьев, 1551 прогноз и 66 раздельных агрегатов.
Повторы LOGO/LONGO/контуров не считаются независимыми; одинаковые train-наборы
переиспользуют один fit. Все метрики доступны по каждому сплиту и группе.

**Полные модели не превзошли постоянный positive-контроль по balanced accuracy:**
0.40–0.48 против 0.50 на LOGO/GroupKFold. В LOGO не распознан ни один из пяти
условно отрицательных опытов; primary GroupKFold распознал hnRNPA1,
conservative GroupKFold — ни одного. Абляция chemistry_sequence дала 0.54 только
в primary GroupKFold; в conservative — 0.44, в LOGO — 0.46. Победитель по test не выбран.

Проверка пропусков показывает, что 15/24 уникальных полных train-fits каждой
модели используют concentration_is_missing. Эти правила не объявляются законами
сборки фибрилл. Sequence в этом компактном пилоте представлена длиной цепи,
аминокислотный порядок не моделируется. Полный кодированный вход имеет 46–52 столбца
с учётом one-hot и missing-флагов: малая глубина не устраняет риск переобучения
при столь малом числе независимых групп. Две пары hCT с противоположными метками
(DFNKF/DANKA и DFNK/FNKF) имеют одинаковые входы этой проекции; аудит сохранён
в `data/reviews/007/results/feature_signature_collisions.tsv`.

**pipeline_evaluation_completed=true; training_ready=false.** Первый групповой
обучающий прогон выполнен и проверен; финальная модель на всех 30 не строилась,
модель для применения не выбиралась. Следующее научное решение — план расширения
независимых отрицательных групп/сопоставленных условий и внешней проверки.
Нельзя подгонять текущие параметры к уже просмотренному outer test.

## Файлы

- `scripts/stage005/`, `scripts/stage006/` и их конфигурации — неизменённые предыдущие этапы.
- `scripts/stage007/` — encoder, модели, метрики, полный прогон, отчёт и 18 тестов.
- `configs/stage007/pipeline.json` — зафиксированная до прогона конфигурация.
- `data/reviews/007/README.md` — научный отчёт с абляциями и ограничениями.
- `data/reviews/007/results/aggregate_metrics.tsv` —66 агрегатов по отдельным контурам/протоколам.
- `data/reviews/007/results/held_out_group_metrics.tsv` —704 строки отчётности по группам.
- `data/reviews/007/results/negative_group_errors.tsv` — конкретные отрицательные ошибки.
- `data/reviews/007/results/fit_audit.tsv` — границы train/test и fitted-state hashes.
- `data/reviews/007/results/predictions.tsv`, `model_artifacts.json` — прогнозы и JSON-деревья.
- `data/reviews/007/results/feature_group_ablation.tsv`, `contour_comparison.tsv` — контроль пропусков и контуров.
- `data/reviews/007/PLAN.md`, `SELFCHECK.md`, `FIXATION.md` — план, самопроверка и команды.

Пакеты 003–006 и исходная база не менялись. Features остаются в 005;
case/group/legacy fold/PMID/source/outcome/endpoint не входят в предикторы.
Single-class ROC/PR/AP/BA выводятся как NULL с причиной. Для negative-only
оценивается specificity, для positive-only — recall. Scores не калиброваны.
PR-AUC (трапецеидальная) и average precision различаются и хранятся отдельно.

## Проверка и воспроизведение из корня amylobert

Нужны локальные пакеты 003–006, предыдущий код и соседний
`../amylodb/data/releases/amylodb-2026.12.03.graph1/`.
Новые пакеты не устанавливались: Biopython 1.85, scikit-learn 1.9.0, NumPy 2.5.2.
Данные, модели и отчёты исключены из Git через `/data/`; сетевых запросов код не делает.

```bash
PYTHONDONTWRITEBYTECODE=1 /Users/kseniasuhanova/miniconda3/bin/python scripts/stage007/test_007.py
PYTHONDONTWRITEBYTECODE=1 /Users/kseniasuhanova/miniconda3/bin/python scripts/stage006/test_006.py
PYTHONDONTWRITEBYTECODE=1 /Users/kseniasuhanova/miniconda3/bin/python scripts/stage005/test_005.py
(cd data/reviews/007 && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c data/reviews/007/PROJECT_SHA256SUMS
```

18+19+25=62 теста, включая полный повторный малый прогон 007 во временном каталоге.
Для явной пересборки текущих результатов и отчёта:

```bash
PYTHONDONTWRITEBYTECODE=1 /Users/kseniasuhanova/miniconda3/bin/python scripts/stage007/run_007.py
PYTHONDONTWRITEBYTECODE=1 /Users/kseniasuhanova/miniconda3/bin/python scripts/stage007/report_007.py
```

Предыдущий корневой README сохранён в `data/reviews/007/input/README_before_007.md`.
Историческая строка README в PROJECT_SHA256SUMS006 проверяется тестом 007 по этому
снимку; остальные файлы — по исходным путям, манифест не переписывается.
Корневой PLAN_006.md всё ещё относится к историческому 005; план 007 находится внутри
своего пакета. Commit/push выполняет пользователь по `data/reviews/007/FIXATION.md`.
