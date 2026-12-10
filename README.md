# amylobert

Пилот предсказывает экспериментально зарегистрированные amyloid_fibrils для
конкретного материала in vitro, при известных условиях и в заданном окне наблюдения.
Принят контракт 002; источник — замороженная AmyloDB 2026.12.03.graph1.

**После 006: 63 кандидата → 29 допущенных кандидатов → 30 опытных ветвей**
(25 positive / 5 conditional_negative). Обе Ure2-ветви сохранены отдельно.
Данные, химия, пропуски и решения 003/004/005 не изменены.

Утверждённый дополнительный фильтр: обе цепи ≥15 aa, покрытие каждой ≥80%,
global identity ≥50%, полное прохождение по всем optimum; similarity не создаёт рёбер.
Полностью проверены 4386 optimum для 1740 задач. Пять прошедших пар уже связаны
обязательными правилами: новых рёбер и объединений нет, неоднозначных пар по фильтру нет.

Группы: **15 group_primary**, **14 group_conservative_ig** (отдельный контроль
sensitivity_ig_superfamily). Подготовлены **45** разбиений LOGO / GroupKFold(K=5) /
LONGO и 1350 назначений train/test. В каждом train оба класса; в каждом сплите
группы своего контура не пересекаются. Межконтурные пересечения основного варианта
отмечены отдельно и не выдаются за отсутствие более широкой родственной связи.

**split_audit_ready=true; training_ready=false.** Следующий этап — исполняемый
pipeline модели с допустимыми пропусками, контрактом метрик и внутренним групповым
подбором параметров, если он потребуется. Модель не обучалась. Нельзя выбирать
протокол по лучшей метрике или считать повторные LOGO/LONGO независимыми опытами.

## Файлы

- `scripts/stage005/`, `configs/stage005/` — неизменённое кодирование/диагностика 005.
- `scripts/stage006/`, `configs/stage006/protocol.json` — полный аудит optimum,
  утверждённые группы, разбиения, отчёт и 19 тестов самопроверки.
- `data/reviews/003/`, `004/`, `005/` — неизменённая история и входы.
- `data/reviews/006/PLAN.md`, `input/accepted_decisions.md` — план и принятые правила.
- `data/reviews/006/README.md` — научный отчёт и ограничения.
- `data/reviews/006/results/group_mapping.tsv` — оба group_id для 30 опытов.
- `data/reviews/006/results/split_audit.tsv` — состав и баланс всех 45 сплитов.
- `data/reviews/006/results/split_assignments.tsv` — каждое назначение train/test.
- `data/reviews/006/results/held_out_group_report.tsv` — отдельный отчёт по группам.
- `data/reviews/006/results/alternative_optima_pairs.tsv` — все 514 задач с альтернативами.
- `data/reviews/006/SELFCHECK.md`, `FIXATION.md` — самопроверка и команды фиксации.

Features остаются в 005; метки, группы, endpoint и provenance не входят в признаки.
«Отрицательная» метка означает conditional_negative в конкретном опыте.
Одноклассовые test-наборы допустимы и явно ограничивают метрики; они не получают
фиктивный ROC-AUC=0. LOGO/GroupKFold дают полное OOF-покрытие, LONGO — только
отрицательные группы со всеми их участниками.

## Проверка и воспроизведение

Команды выполняются из корня amylobert. Требуются локальные пакеты прошлых этапов,
код 005 и соседний `../amylodb/data/releases/amylodb-2026.12.03.graph1/`.
Новые пакеты не устанавливались: Biopython 1.85, scikit-learn 1.9.0, NumPy 2.5.2.
Данные и ревью исключены из Git через `/data/`; новый код не делает сетевых запросов.

```bash
PYTHONDONTWRITEBYTECODE=1 /Users/kseniasuhanova/miniconda3/bin/python scripts/stage006/test_006.py
PYTHONDONTWRITEBYTECODE=1 /Users/kseniasuhanova/miniconda3/bin/python scripts/stage005/test_005.py
(cd data/reviews/006 && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c data/reviews/006/PROJECT_SHA256SUMS
```

Для пересборки только текущих вычисляемых файлов:

```bash
PYTHONDONTWRITEBYTECODE=1 /Users/kseniasuhanova/miniconda3/bin/python scripts/stage006/alignments_006.py
PYTHONDONTWRITEBYTECODE=1 /Users/kseniasuhanova/miniconda3/bin/python scripts/stage006/splits_006.py
PYTHONDONTWRITEBYTECODE=1 /Users/kseniasuhanova/miniconda3/bin/python scripts/stage006/report_006.py
```

Корневой PLAN_006.md исторически содержит план **005** и не переименован.
Прежний README сохранён в `data/reviews/006/input/README_before_006.md`:
тест 006 проверяет историческую строку README из PROJECT_SHA256SUMS 005 по этому
снимку. Остальные файлы 005 проверяются по исходным путям, сам манифест не меняется.

Git-репозиторий создан пользователем. Коммиты и публикацию пользователь выполняет
самостоятельно; команды подготовки diff и локального архива — в FIXATION.md этапа 006.
