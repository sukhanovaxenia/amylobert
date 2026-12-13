"""Deterministic evidence tables from authored curation; no model operations."""
from pathlib import Path
import argparse,csv,json
D=Path(__file__).resolve().parents[4]/'data/reviews/013/step2_ache'
GENERATED=['proposed_passport_updates.json','proposed_passport_updates.tsv','positive_em_branches.json','positive_em_branches.tsv','assay_separation.json','assay_separation.tsv','summary.json','REPORT.md']
def build(out):
 out=Path(out);out.mkdir(parents=True,exist_ok=True)
 def dump(name,x):(out/name).write_text(json.dumps(x,ensure_ascii=False,sort_keys=True,indent=2,allow_nan=False)+'\n')
 def emit(name,rows):
  dump(name+'.json',rows)
  fields=list(dict.fromkeys(k for r in rows for k in r))
  with (out/(name+'.tsv')).open('w',newline='') as f:
   w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader()
   for r in rows:w.writerow({k:'' if v is None else json.dumps(v,ensure_ascii=False) if isinstance(v,(dict,list,bool)) else v for k,v in r.items()})
 rows=json.loads((D/'curation.json').read_text());emit('proposed_passport_updates',rows)
 em=[]
 for r in rows:
  em.append(dict(record_id=r['record_id'],branch_id='pmid:18350169|'+r['mutation']+'|EM_36h_pH7.2',sequence=r['sequence'],mutation=r['mutation'],
   source_locator='Fig1 sequence; Fig9A labeled panel + Results morphology paragraph; Methods Electron microscopy',
   outcome='amyloid_fibrils_observed',label='positive',endpoint='negative_stain_EM',
   negative_stain_is_method_not_outcome=True,concentration_value=200,concentration_unit='µM',pH=7.2,
   buffer_salts='50 mM NaH2PO4, pH 7.2 (as reported)',obs_time_value=36,obs_time_unit='h',
   same_arm_window_verified=True,temperature=None,temperature_status='not specified in EM paragraph; ThT 37C and CD 20C not transferred',
   agitation=None,seeding=None,NaCl=None,solvent_additives=None,
   unspecified_condition_status='not specified for EM incubation; not interpreted as absent',
   morphology=r['morphology'],assay_control='WT positive fibrils in Fig9A, same EM series',
   control_limitations='representative micrographs; EM-specific replicate count and detection limit not given',
   grid_preparation='Formvar-coated 400 mesh copper grids; air dry; water wash; 2% aqueous uranyl acetate; Zeiss Omega 912',
   seq_effective=None,n_terminus=None,c_terminus=None,chemistry_status='Methods refers to synthesis ref23; termini/caps/purity not verified here',
   admitted_to_pilot=False,automatic_record_relabel=False))
 emit('positive_em_branches',em)
 assays=[dict(assay='EM',locator='Fig9A + Results + Methods Electron microscopy',scope='E2/A and K14/A explicitly named',window='36 h before grid preparation',result='fibrils observed',supports_negative=False,transfer_to_negative_passport=False,
  explanation='The 36-hour window belongs to a positive morphological observation, not to the CPAD negative label.'),
 dict(assay='CD',locator='Fig2 + Results conformational transition; Methods CD',scope='acidic and neutral peptide series',window='neutralization and 24-hour context; no candidate-specific negative EM window established',result='random coil at acidic pH; beta-sheet at neutral pH for both mutants',supports_negative=False,transfer_to_negative_passport=False,
 explanation='Secondary-structure readout does not establish a direct negative fibril morphology endpoint. CD acquisition at 20C is not an EM incubation temperature.'),
 dict(assay='ThT',locator='Fig3/Fig4 + Results + Methods fibrilization assays',scope='concentration and ionic-strength series',window='kinetic curves; not substituted for EM incubation',result='E2/A low plateau; K14/A altered rapid/unstable assembly; salts affect fluorescence kinetics',supports_negative=False,transfer_to_negative_passport=False,
 explanation='Low fluorescence is not absence of fibrils. ThT 37C/shaking and salt-series concentrations must not be copied to EM. 165 µM is dye concentration, not peptide concentration.'),
 dict(assay='CPAD classification',locator='Workbook peptide rows1747/1752; site page59 modal P-1746/P-1751',scope='record-level Non-amyloid labels',window=None,result='classification exists; experimental rationale unspecified',supports_negative=False,transfer_to_negative_passport=False,
 explanation='No arm, time, pH, concentration or method linked to the negative label in the inspected workbook/modal. No evidence that it encodes an acidic/early experiment.')]
 emit('assay_separation',assays)
 dump('summary.json',dict(stage='013',checkpoint='step2_ache',records_reviewed=2,exact_sequence_mappings_verified=2,
  original_negative_labels_confirmed=2,negative_label_meaning_verified=0,positive_em_branches_verified=2,
  proposed_negative_queue_exclusions=2,applied_exclusions=0,global_record_labels_changed=0,
  new_admissions=0,cohort_experiments=30,positive=25,conditional_negative=5,
  training_ready=False,model_fit_performed=False,prior_packages_modified=False,stage_complete=False,
  next_priority='user review of AChE exclusion proposal; Galectin-7 PMID25172508 per stage013 plan'))
 (out/'REPORT.md').write_text('''# Этап 013, шаг 2 — AChE / PMID 18350169

Проверены оригинальные Fig. 1 и Fig. 9, основной текст, физические строки исходного
Excel CPAD и текущие карточки CPAD. Для обеих цепей подтверждён положительный EM-опыт;
отрицательная метка каталога не имеет подтверждённой экспериментальной ветви.
Предложение: исключить обе записи из очереди отрицательных примеров. Решение пока не
применено к прошлым пакетам, выпуску AmyloDB или когорте.

## Точное соответствие идентификаторов и последовательностей

| AmyloDB / строка Excel | Поле Entry в CPAD | Мутант | Цепь Fig. 1 | Метка CPAD |
|---|---|---|---|---|
| CPAD_1747 / 1747 | P-1746 | E2/A | AAFHRWSSYMVHWK | Non-amyloid |
| CPAD_1752 / 1752 | P-1751 | K14/A | AEFHRWSSYMVHWA | Non-amyloid |

WT в Fig. 1: AEFHRWSSYMVHWK. E2/A — вторая цепь слева, K14/A — последняя справа.
Замены сверены визуально, а не только выведены из имени мутанта. Fig. 1 представляет
предсказание вторичной структуры и используется здесь только для проверки цепей.

Локальные ID создаются парсером как CPAD_{номер физической строки Excel}; столбец Entry
даёт точный переход к сайту. Следовательно, нельзя искать CPAD_1747 как P-1747:
последний относится к F3A; P-1752 — к WT из другой статьи. Переход к статье подтверждён
также явными PMID=18350169, Mutant и P22303 в исходных строках. Совпадение строки
аминокислот не использовалось как единственное основание provenance.

Обе метки Non-amyloid присутствуют и в исходном Excel, и в текущем сайте. Выпуск
AmyloDB сохраняет is_amyloid=False. Для этих двух меток инверсия при импорте не обнаружена.
Причина классификации в CPAD неизвестна: ни просмотренные карточки, ни поля Excel не
задают отрицательный метод, режим, окно или конкретную панель. Нельзя объявить причиной
низкий ThT, кислый pH или ошибку авторов CPAD без отдельного свидетельства. Поле
Amyloid Structure=No structures означает отсутствие структурной записи и не служит
доказательством отсутствия фибрилл.

## Прямой положительный EM-опыт

В Fig. 9A панели E2/A и K14/A подписаны; фибриллы видимы, Results прямо описывает их.
Для E2/A они короче и менее обильны, чем WT, с указанной шириной около 15 nm.
Для K14/A описаны более короткие, тонкие, переплетённые фибриллы, ширина 5.5–8.5 nm.
WT той же серии — положительный контроль; это не отдельный независимый отрицательный
контроль. Предел обнаружения и число EM-повторов в проверенном описании не заданы.

Methods Electron microscopy задаёт 200 µM пептида, 50 mM NaH2PO4, pH 7.2 и 36 часов
инкубации до нанесения на сетку. Эти значения относятся к положительной EM-ветви.
Отрицательное контрастирование 2% uranyl acetate — название метода, не отрицательный исход.
Температура EM, agitation и seeding остаются NULL; 37°C/встряхивание из ThT и 20°C из
CD не перенесены. Добавочные соли/растворители не объявлены отсутствующими.

## Почему кислый/CD/ранний режим не спасает отрицательную метку

CD показывает random coil при кислых условиях и переход к beta-sheet при нейтрализации
для этих мутантов, но это не прямое отрицательное наблюдение морфологии фибрилл.
Низкое плато ThT у E2/A тоже не эквивалентно отсутствию фибрилл: EM показывает фибриллы.
ThT при 37°C со встряхиванием — отдельный протокол; 165 µM относится к красителю.
36 часов нельзя переносить в отрицательный паспорт, а период CD/лаг-фазу — в EM.
Различие условий может объяснять различия методов вообще, но связь такой ветви с
конкретной отрицательной меткой CPAD здесь не установлена.

## Предлагаемое решение и оставшиеся ограничения

proposed_decision=EXCLUDE_FROM_NEGATIVE_QUEUE_source_label_conflict для обеих записей;
decision_applied=false. Положительные наблюдения оформлены отдельно в positive_em_branches.
Это не глобальная замена record-метки на positive при любых условиях и не новый допуск.
Отрицательные endpoint/window остаются false/NULL. Разделены подтверждение наличия метки
в каталоге и подтверждение её экспериментального смысла; второе не достигнуто.

N-/C-концы, кэпы, чистота и seq_effective остаются NULL: Methods ссылается на синтез
в ref23 (Cottingham et al., 2003); эту работу здесь не использовали для достраивания химии.
Если положительные ветви будут включаться в расширенную когорту, нужны полная химия и
совместный граф. Оба варианта имеют одного родителя и статью, поэтому не являются двумя
независимыми группами. Длина 14 aa исключает новые рёбра по пороговому выравниванию006,
но не отменяет обязательные связи родителя/статьи. Старый контекстный граф012_cycle2
не находил пути к когорте30, однако полная независимость не доказана; граф здесь не пересчитан.

Заморожены 003–012, 012_cycle2 и 013/step1_amylome: 465 файлов; прежний код/конфиги:
48 файлов; выпуск AmyloDB: 21 файл. Когорта30 (25/5), training_ready=false и
model_fit_performed=false сохранены. Git/README не меняются в промежуточном шаге.
Проверка включает детерминированную пересборку таблиц/отчёта и SHA всех входов.
Этап013 целиком не завершён; следующий запланированный пункт — Galectin-7/25172508.

## Источники и локаторы

- Статья: https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0001834
- Fig.1: https://journals.plos.org/plosone/article/figure?id=10.1371/journal.pone.0001834.g001
- Fig.9: https://journals.plos.org/plosone/article/figure?id=10.1371/journal.pone.0001834.g009
- CPAD: https://web.iitm.ac.in/bioinfo2/cpad2/peptides/?page=59 (P-1746 и P-1751).
- Исходный Excel: sources/cpad-workbook-rows.json содержит путь, SHA и все поля двух строк.

HTML, оригинальные рисунки, предпросмотр Fig.9, снимок двух строк выпуска и код парсера
сохранены в sources/. Дата доступа: 2026-12-12. Источник PLOS опубликован по CC BY.
''')
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--output',type=Path,default=D);build(a.parse_args().output)
