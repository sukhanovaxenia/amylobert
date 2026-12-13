"""Build deterministic Galectin-7 audit outputs; no admission or model fitting."""
from pathlib import Path
import argparse,json,csv
D=Path(__file__).resolve().parents[4]/'data/reviews/013/step3_galectin7'
GENERATED=['proposed_passport_updates.json','proposed_passport_updates.tsv','figure_audit.json','figure_audit.tsv','summary.json','REPORT.md']
def build(out):
 out=Path(out);out.mkdir(parents=True,exist_ok=True)
 def dump(n,x):(out/n).write_text(json.dumps(x,ensure_ascii=False,sort_keys=True,indent=2,allow_nan=False)+'\n')
 def emit(n,rows):
  dump(n+'.json',rows)
  with (out/(n+'.tsv')).open('w',newline='') as f:
   w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)),delimiter='\t',lineterminator='\n');w.writeheader()
   for r in rows:w.writerow({k:'' if v is None else json.dumps(v,ensure_ascii=False) if isinstance(v,(list,dict,bool)) else v for k,v in r.items()})
 rows=json.loads((D/'curation.json').read_text());emit('proposed_passport_updates',rows)
 inventory=[
 dict(figure='Fig1E',pdf_page=4,method='TEM',materials=['full_length_Gal7'],outcome='short curled fibrillar structures inconsistent with amyloid morphology',window='3 h at pH2',target_peptides_present=False,usable_as_target_negative=False,reason='Different material: full-length protein, not any of the five peptides.'),
 dict(figure='Fig2',pdf_page=5,method='structure/sequence diagram',materials=['Gal7 parent and domains'],outcome='material context',window=None,target_peptides_present=True,usable_as_target_negative=False,reason='Sequence/structure annotation, not experimental negative morphology.'),
 dict(figure='Fig3A/B',pdf_page=6,method='ThT',materials=['Gal S1-F2','Gal S5-S6a','Gal S3-S4 (B; A not shown)','Gal S4-S5 (B; A not shown)','positive controls and other materials'],outcome='low fluorescence for candidates',window='A: 7-day series; B: pH series at 3/48 h',target_peptides_present=True,usable_as_target_negative=False,reason='Dye readout; S3-S4/S4-S5 time courses not displayed. Not direct morphology.'),
 dict(figure='Fig3D',pdf_page=6,method='TEM',materials=['Gal S3-S5 (S31-Q67)','Gal S2-F1 (R120-F136)'],outcome='positive fibrils',window='3 h and 48 h, respectively, pH2',target_peptides_present=False,usable_as_target_negative=False,reason='Positive controls on different peptides; cannot transfer result or sample age.'),
 dict(figure='Fig4A',pdf_page=7,method='ThT and positional constructs',materials=['Phe33-Gln67','other S3-S5 analogs'],outcome='Phe33-Gln67 low ThT over 7 days',window='3,6,18 h;1,3,5,7 days',target_peptides_present=True,usable_as_target_negative=False,reason='Candidate appears in kinetic/construct panel, not in corresponding EM panel.'),
 dict(figure='Fig4B',pdf_page=7,method='TEM',materials=['S31-Q67','F33-K65','S31-K65','H34-K65','R32-E66','F33-S64','V35-K65','F33-N63'],outcome='eight positive morphological panels',window=None,target_peptides_present=False,usable_as_target_negative=False,reason='F33-Q67 absent. Eight panel labels visually verified; seven-day ThT endpoint is not an EM timestamp.'),
 dict(figure='Fig4D',pdf_page=7,method='TEM',materials=['R120-F136','L121-R134','L121-F136'],outcome='positive fibrils',window=None,target_peptides_present=False,usable_as_target_negative=False,reason='Different peptides.'),
 dict(figure='Fig5B',pdf_page=8,method='TEM',materials=['seeded S31-Q67','seeded F33-K65'],outcome='extended fibrils',window='18 h',target_peptides_present=False,usable_as_target_negative=False,reason='Seeded experiments on other peptides.'),
 dict(figure='Fig6C',pdf_page=9,method='TEM',materials=['R120-F136 plus Gal F3-F5','L121-R134 plus Gal F3-F5'],outcome='positive fibrils in mixtures',window=None,target_peptides_present=False,usable_as_target_negative=False,reason='Mixtures, not isolated target peptides. S1-F2/S5-S6a occur in modulation ThT panels, not these TEM panels.'),
 dict(figure='Fig7C / Results',pdf_page=10,method='TEM',materials=['trypsin digests of Gal7'],outcome='3-hour digest positive; other digest samples described as not showing same morphology (not shown)',window='72 h incubation after 3 h digestion for shown positive',target_peptides_present=False,usable_as_target_negative=False,reason='Unresolved digestion mixtures; cannot assign to a named synthetic peptide or import the 72-hour window.'),
 dict(figure='Fig8',pdf_page=11,method='mechanistic schematic',materials=['proposed PLCA process'],outcome='conceptual model',window=None,target_peptides_present=False,usable_as_target_negative=False,reason='Not an endpoint measurement.')]
 emit('figure_audit',inventory)
 dump('summary.json',dict(stage='013',checkpoint='step3_galectin7',records_reviewed=5,negative_morphology_verified=0,
  tht_windows_verified=5,explicit_free_termini=4,narrative_negative_claims_method_unresolved=2,proposed_defer=5,
  new_admissions=0,applied_decisions=0,cohort_experiments=30,positive=25,conditional_negative=5,
  training_ready=False,model_fit_performed=False,prior_packages_modified=False,stage_complete=False,
  publisher_supplement_inventory_verified=False,supplement_absence_proven=False))
 (out/'REPORT.md').write_text('''# Этап 013, шаг 3 — Galectin-7 / PMID 25172508

Во всех пяти случаях предлагаем сохранить DEFER. В доступном полном тексте и
рисунках не найден прямой отрицательный морфологический endpoint для целевого
пептида с привязанным возрастом образца. Это неполнота доказательств, не доказательство
положительного исхода и не основание объявить ошибочными метки CPAD.

| Запись | CPAD Entry | Материал | Что подтверждено | Что мешает допуску |
|---|---|---|---|---|
| CPAD_1882 | P-1881 | Gal S5-S6a | Низкий ThT, 7 дней; свободные концы | Нет прямого отрицательного TEM и возраста его образца |
| CPAD_1899 | P-1898 | Gal S4-S5 | Низкий ThT и текст об отсутствии фибрилл за 7 дней, not shown; свободные концы | Метод отрицательного наблюдения не назван; TEM-образец не установлен |
| CPAD_1924 | P-1923 | Gal S1-F2 | Низкий ThT, 7 дней; свободные концы | Нет прямого отрицательного TEM и возраста его образца |
| CPAD_1938 | P-1937 | Gal S3-S4 | Низкий ThT и текст об отсутствии фибрилл за 7 дней, not shown; свободные концы | Метод отрицательного наблюдения не назван; TEM-образец не установлен |
| CPAD_1973 | P-1972 | Phe33-Gln67 | Позиционный аналог и низкий ThT, 7 дней | Нет отрицательного TEM/окна; химия концов не подтверждена |

## Проверка изображений и методов

Получен оригинальный 13-страничный PDF; Fig.3 (PDF p6) и Fig.4 (p7) сверены визуально.
Fig.3D показывает положительные Gal S3-S5 и Gal S2-F1, с окнами 3 и 48 h.
Fig.4B содержит восемь подписанных препаратов: S31-Q67, F33-K65, S31-K65, H34-K65,
R32-E66, F33-S64, V35-K65 и F33-N63. F33-Q67 среди них нет, хотя он представлен в Fig.4A.
S3-S4 и S4-S5 отсутствуют среди временных кривых Fig.3A (Results: not shown), но
присутствуют в pH-серии Fig.3B. Поэтому все восемь точек Fig.3A нельзя считать отдельно
показанными измерениями этих двух цепей; семидневный результат имеется в тексте.

Фраза об отсутствии фибрилл у S3-S4/S4-S5 сохранена как самостоятельное авторское
утверждение с семидневным окном. Не утверждаем, что EM не проводилась: её проведение
и результат для этих препаратов не установлены. Общие TEM Methods говорят об аликвотах
из ThT-реакций, но не перечисляют все образцы и не доказывают TEM для каждой цепи/точки.
Таким образом, narrative_claim_window=7 days, но negative_morphology_window=NULL.

Fig.1E и Results прямо описывают не соответствующие амилоидной морфологии структуры
после 3 h для полноразмерного Gal-7. Это другой материал, перенос на пять пептидов
запрещён. Fig.5B относится к затравленным положительным пептидам, Fig.6C — к смесям,
Fig.7 — к протеолитическим смесям. Даже отрицательное EM-описание других гидролизатов
в Results не разрешает приписывать результат отдельному синтетическому пептиду.
Все эти исключённые сопоставления перечислены в figure_audit.tsv.

## Условия и химия

ThT-инкубация четырёх исходных пептидов: 500 µM; Phe33-Gln67: 200 µM; pH2.0,
37°C, 50 mM citrate-HCl/citrate и 100 mM NaCl. Свободные NH2/COOH и последовательности
четырёх исходных пептидов явно указаны в Methods. Для позиционного аналога химия концов
и seq_effective остаются NULL. Чистота синтетических фрагментов по поставщику >85% HPLC.
DMSO применялся в части опытов; конкретное применение и финальная доля по строкам
не установлены. Agitation/seeding остаются NULL. pH8.5 относится к раствору измерения
ThT, pH7.0 — к TEM-контрастированию; это не pH инкубации. Время 1 min — выдержка перед
измерением красителя, не окно формирования фибрилл.

## Приложения и границы доступа

В просмотренной странице PMC доступны основной текст, восемь рисунков и PDF;
ссылок на supplement не обнаружено. PDF содержит 13 страниц, не содержит встроенных
вложений; ссылок на дополнительные материалы при проверке текста не найдено.
Инвентарь дополнительных материалов на сайте издателя не подтверждён: ScienceDirect
показал CAPTCHA. Не заявляем, что приложения никогда не существовали или что они
проверены, если они не были доступны. Журнал доступа различает успешное получение PDF,
HTML-проверки доступа, ошибки API и неиспользованный запрос с неверным PII.

## Решение и следующий адресный запрос

Сохранить DEFER для 5/5, новых допусков 0. Для S3-S4/S4-S5 нужен протокол или
подписанный результат, связывающий отрицательное наблюдение с TEM/структурным методом,
идентичностью образца и сроком. Для S1-F2/S5-S6a/F33-Q67 нужны такие же данные самого
наблюдения; для F33-Q67 дополнительно спецификация химии концов. Обращения авторам
не отправлялись. Предложение переписки здесь не является разрешением на её отправку.

Пять записей имеют одного родителя P47929 и статью; они не представляют пять независимых
групп. Контекстный граф012_cycle2 не находил пути к когорте30, но полная независимость
не доказана; совместный граф в этом ограниченном шаге не пересчитывался.
Старые пакеты/метки/README/Git не изменены, когорта30 (25/5) и training_ready=false
сохранены. Это промежуточный шаг013, не завершение всего этапа.

Источники: https://pmc.ncbi.nlm.nih.gov/articles/PMC4200272/ ;
https://pmc.ncbi.nlm.nih.gov/articles/PMC4200272/pdf/zbc29195.pdf ;
https://doi.org/10.1074/jbc.M114.592998 .
Локальные первичные байты, выдержки строк исходного Excel CPAD, снимок пяти строк выпуска,
визуальные страницы и SHA сохранены в sources/. Дата проверки: 2026-12-12.
''')
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--output',type=Path,default=D);build(a.parse_args().output)
