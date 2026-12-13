"""Build deterministic proposal artifacts; never alter frozen decisions or train models."""
from pathlib import Path
import csv, json, argparse
D=Path(__file__).resolve().parents[4]/'data/reviews/013/step6_helix8520484'
GENERATED=['proposed_passport_updates.json','record_audit.tsv','method_scope_audit.json','summary.json','REPORT_STEP6.md']
PROPOSAL='EXCLUDE_FROM_NEGATIVE_QUEUE_non_amyloid_assay_scope'
# Manually transcribed against the full-page Fig.1 image, with comparative chains separated.
MAPPING={
 'CPAD_1768':('CheY-B','comparative_chain_not_exact','EDGVDALNKLQAGGF','Fig.1 parent CheY; Fig.2B/3B; Table2 helix2'),
 'CPAD_1769':('ComA-2','direct_assayed_sequence','EPSEQFIKQHDFSSY','Fig.1 underlined; Table1; Fig.2B/3B'),
 'CPAD_1770':('ComA-4','direct_assayed_sequence','EVEDYFEEAIRAGLH','Fig.1 underlined; Table1; Fig.2D/3D; Fig.6'),
 'CPAD_1772':('p21-B','comparative_parent_sequence_only','EYSAMRDQYMRTGEG','Fig.1 parent p21; Fig.4A/5A; Table2 helix2'),
 'CPAD_1781':('Ara-2','direct_assayed_sequence','RFRAVTSAYYRGAVG','Fig.1 underlined; Table1; Fig.4A/5A'),
 'CPAD_1807':('CheY-C','comparative_chain_not_exact','MDGLELLKTIRADSAM','Fig.1 parent CheY; Fig.2C/3C; Table2 helix3'),
 'CPAD_1814':('ComA-3','direct_assayed_sequence','VNGMELSKQILQENPH','Fig.1 underlined; Table1; Fig.2C/3C'),
 'CPAD_1818':('Ara-4','direct_assayed_sequence','AVSVEEGKALAEEEGLF','Fig.1 underlined; Table1; Fig.4C/5C; Table2 footnote c'),
 'CPAD_1831':('Ara-1','comparative_parent_sequence_only','AVGKSNLLSRYARNEFSA','Fig.1 parent Ara; p1581 comparative paragraph; Table2 helix1'),
 'CPAD_1858':('CheY-A','comparative_chain_not_exact','DFSTMRRIVRNLLKELGFN','Fig.1 parent CheY; Fig.2A/3A; Table2 helix1'),
 'CPAD_1868':('ComA-1','direct_assayed_sequence','DHPAVMEGTKTILETDSNLS','Fig.1 underlined; Table1; Fig.2A/3A'),
 'CPAD_1896':('Ara-3','direct_assayed_sequence','TRRTTFESVGRWLDELKIHSD','Fig.1 underlined; Table1; Fig.4B/5B'),
}
def load(n):return json.loads((D/n).read_text())
def dump(o,n,v):(o/n).write_text(json.dumps(v,ensure_ascii=False,sort_keys=True,indent=2,allow_nan=False)+'\n')
def build(o):
 o.mkdir(parents=True,exist_ok=True);rows=[]
 for prior in load('sources/prior-passports.json'):
  r=dict(prior);rid=r['record_id'];name,status,paperseq,locator=MAPPING[rid];direct=status=='direct_assayed_sequence'
  r.update(proposed_decision=PROPOSAL,decision_applied=False,label_changed=False,pilot_admissible=False,
   source_access_status='full_text_available_and_read_10_pages',full_text_read=True,
   source_row_status=status,source_row_locator=locator,source_peptide_label=name,
   source_peptide_label_status='verified_assayed_chain' if direct else 'comparative_context_not_exact_assayed_material',
   source_sequence_context=paperseq,source_sequence_context_type='underlined_assayed_chain' if direct else 'parent_segment_only',
   assayed_sequence_verified=direct,source_row_and_label_verified=False,
   catalogue_source_field='AmyLoad',catalogue_label='Non-amyloid',catalogue_to_publication_link_verified=True,
   catalogue_label_meaning_verified=False,catalogue_label_generation_rule=None,
   assay_scope='secondary_structure_CD_NMR_with_concentration_dependence_test',
   negative_endpoint='No direct amyloid-fibril negative morphology reported in this full article',
   negative_direct_endpoint_verified=False,arm_window_verified=False,
   verification_status='full_article_scope_reviewed; queue_exclusion_proposed_not_applied',
   reason='CD/NMR helicity and concentration dependence do not establish absence of amyloid fibrils in a defined observation window',
   no_aggregation_verified=False,amyloid_positive_verified=False,
   chemical_form_status='free_ends_explicit_for_ComA4_other_modifications_unresolved' if rid=='CPAD_1770' else 'not_fully_resolved',
   chemical_form_verified=False,assayed_material_verified=False,
   assayed_material='synthetic peptide; exact assayed chain in Fig.1' if direct else 'catalogue peptide; comparative material not fully verified in8520484',
   branch_id=f'pmid:8520484|CPAD|{name}|secondary_structure',
   branch_id_status='secondary_structure_series_not_amyloid_arm' if direct else 'comparative_context_bucket_not_verified_assayed_arm',
   conditions_status='CD conditions stored separately; amyloid arm absent',
   assay_control=None,assay_control_status='No amyloid-fibril assay control; TFE/NMR used as secondary-structure checks',
   new_independent_group_count=0,no_overlap_in_both_contours_verified=False,
   graph_category='excluded_scope_proposal_independence_not_certified',
   known_context_overlap=False,group_independence_checked='prior012_cycle2_context_only_no_new_graph',
   blocking_reasons=['wrong_assay_scope_for_negative_fibril_label','no_direct_negative_fibril_morphology','no_fibril_observation_window','chemical_form_not_fully_verified','independence_not_certified']+([] if direct else ['comparative_assayed_chain_requires_earlier_source']),
   provenance_transferred_from_graph_or_sequence=False,cd_condition_context=[])
  if direct:
   r['cd_condition_context']=[
    dict(method='far_UV_CD',solvent='aqueous',pH=2.5 if rid=='CPAD_1770' else 7.0,temperature_C=5,concentration_value=10 if rid=='CPAD_1818' else 500,concentration_unit='uM',buffer='5 mM phosphate',locator='Fig.2 caption p1579' if name.startswith('ComA') else 'Fig.4 caption p1582',incubation_duration=None,amyloid_endpoint=False),
    dict(method='far_UV_CD',solvent='30 percent v/v TFE in water',pH=7.0,temperature_C=5,concentration_value=20,concentration_unit='uM',buffer='5 mM phosphate',locator='Fig.3 caption p1580' if name.startswith('ComA') else 'Fig.5 caption p1583',incubation_duration=None,amyloid_endpoint=False)]
   r['synthesis_context']=dict(method='solid_phase_Fmoc_PyBOP',purity_HPLC='>98%',validation='amino_acid_analysis_and_MALDI_TOF_mass',locator='pp1584-1585 Peptide synthesis',free_ends_not_inferred_from_deprotection=True)
  else:r['synthesis_context']=None
  if rid=='CPAD_1770':r.update(n_terminus='free',c_terminus='free',termini_evidence='p1582 NMR analysis explicitly says no chemically protected ends')
  else:r['termini_evidence']=None
  r['aggregation_caveat']={
   'CPAD_1818':'Ara-4 aggregates; Table2 marks strong aggregation; no pH condition with concentration-independent CD found; CD recorded at10uM; fibrillar morphology untested',
   'CPAD_1770':'ComA-4 CD changes on dilution atpH7 but notpH2.5; pH2.5 selected for aqueous CD/NMR; not a negative amyloid endpoint',
  }.get(rid,'No sequence-specific fibril conclusion; general solubility/CD concentration test is not a morphology endpoint')
  rows.append(r)
 rows.sort(key=lambda r:int(r['record_id'].split('_')[1]));dump(o,'proposed_passport_updates.json',rows)
 fields=['record_id','sequence','sequence_length','source_peptide_label','source_row_status','source_sequence_context','source_row_locator','assayed_sequence_verified','negative_direct_endpoint_verified','observation_window','aggregation_caveat','proposed_decision','decision_applied']
 with (o/'record_audit.tsv').open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader()
  for r in rows:w.writerow({k:('NULL' if r[k] is None else str(r[k]).lower() if isinstance(r[k],bool) else r[k]) for k in fields})
 methods=[
  dict(locator='pp1577-1584; Figures1-6; Tables1-2',scope='Helical propensity comparison of ComA/Ara with earlier CheY/p21/Fxn data',is_negative_fibril_endpoint=False),
  dict(locator='p1585 Aggregation test',scope='CD concentration dependence at500 and10uM; search overpH for association effects; not microscopy',is_negative_fibril_endpoint=False,aggregation_not_studied_claim=False),
  dict(locator='p1581 Table2 footnote c and text; p1585',scope='Ara-4 and non-target ComA-5 concentration dependence; p21 helix1 aggregates with beta-sheet CD but is not targetp21-B',is_negative_fibril_endpoint=False),
  dict(locator='p1582 NMR; p1585 methods',scope='ComA-4 secondary structure;200ms NOESY/80ms TOCSY are acquisition mixing times',is_negative_fibril_endpoint=False),
  dict(locator='p1585 Peptide synthesis',scope='3h resin cleavage is synthesis time, not an incubation window',is_negative_fibril_endpoint=False),
  dict(locator='Full article10 pages1577-1586',scope='No EM/AFM/fibril-specific morphological experiment or ThT/CongoRed assay reported; bounded claim about this article only',is_negative_fibril_endpoint=False),
 ]
 dump(o,'method_scope_audit.json',methods)
 b=load('baseline.json')
 summary=dict(records_reviewed=len(rows),unique_sequences=len({r['sequence'] for r in rows}),direct_assayed_sequences=sum(r['assayed_sequence_verified'] for r in rows),comparative_context_records=sum(not r['assayed_sequence_verified'] for r in rows),comparative_chain_discrepancies=3,proposed_negative_queue_exclusions=12,decisions_applied=0,new_admissions=0,new_independent_groups=0,negative_fibril_windows_verified=0,training_ready=False,model_fit_performed=False,cohort_experiments=30,positive=25,conditional_negative=5,prior_packages_modified=False,stage_complete=False,full_text_read=True,article_pages=10,prior_graph_rows_checked=24,frozen_review_files=len(b['frozen_review_files_sha256']),frozen_code_config_files=len(b['code_config_sha256']),frozen_release_files=len(b['release_sha256']),priority1_summary_modified=False,all_six_steps_records=178,all_six_steps_proposed_exclusions=14,all_six_steps_defer=164,next_requested_tail='pmid:14691246')
 dump(o,'summary.json',summary)
 table='\n'.join(f"| {r['record_id']} | `{r['sequence']}` | {r['source_peptide_label']} | {'Цепь опыта в Fig.1' if r['assayed_sequence_verified'] else 'Сравнительный контекст; материал не закрыт'} |" for r in rows)
 report=f'''# 013.6 — PMID 8520484: самопроверка типа опыта и 12 записей

Дата: 2026-12-12. Предложение для **12/12**: `EXCLUDE_FROM_NEGATIVE_QUEUE_non_amyloid_assay_scope`, `decision_applied=false`. Исходные решения DEFER и метки базы не изменены. Исключение из очереди доказанных отрицательных опытов не означает переклассификацию в положительные.

## Источник и предел вывода

Muñoz, Blanco, Serrano. Protein Science 1995;4:1577–1586. DOI 10.1002/pro.5560040816, PMID 8520484, PMCID PMC2143182. [Полный текст](https://pmc.ncbi.nlm.nih.gov/articles/PMC2143182/), [PDF](https://pmc.ncbi.nlm.nih.gov/articles/instance/2143182/pdf/8520484.pdf). Получен и прочитан полный 10-страничный PDF; визуально сверены Fig. 1, Tables 1–2 и Methods. Ответ HTTP 200 при прямой загрузке HTML содержал проверку доступа и не использован как текст статьи.

Работа изучает вторичную структуру посредством CD, эффект 30% TFE и NMR ComA-4. **Раздел Aggregation test есть:** он проверяет концентрационную зависимость CD, а не морфологию фибрилл. В полном тексте не описаны EM/AFM или анализ амилоидных красителей. Нет отрицательного фибриллярного endpoint и связанного с ним окна. Нельзя называть все 12 «отрицательными по альфа-спирали»: у ряда препаратов есть спиральность, особенно у ComA-4.

Исходный CPAD workbook подтверждает 12 ссылок на 8520484, метку Non-amyloid и upstream-поле AmyLoad. Механизм назначения этой метки в AmyLoad здесь не восстановлен; нельзя утверждать, что авторы статьи сами дали такую метку. Расчётные столбцы PASTA/TANGO/AGGRESCAN не являются экспериментом.

## Построчное соответствие

| Запись | Каталожная цепь | Контекст статьи | Степень подтверждения |
|---|---|---|---|
{table}

**7 цепей** прямо показаны подчёркиванием в Fig. 1: ComA 1–4 и Ara 2–4. Tables 1–2 содержат процент спиральности по названиям пептидов, а не список отрицательных амилоидных опытов.

**5 записей** относятся к предыдущей сравнительной работе: CheY-A/B/C, p21-B и Ara-1. Для p21-B/Ara-1 строка видна в родительской последовательности Fig. 1, но это не спецификация синтезированного образца. Для CheY каталожные строки отличаются от соответствующего контекста Fig. 1:

- EDGVDALNKLQAGGY / EDGVDALNKLQAGGF;
- MDGLELLKTIRADSAY / MDGLELLKTIRADSAM;
- DFSTMRRIVRNLLKELGYN / DFSTMRRIVRNLLKELGFN.

Эти сегменты приведены для диагностики, не как предлагаемые исправления цепей. Нельзя без раннего первоисточника объяснять расхождения Tyr-заменами или приписывать конкретную химию.

Статья явно ссылается на Muñoz et al. (1995) по сравнительным данным. Название соответствует [PMID 7723021](https://pubmed.ncbi.nlm.nih.gov/7723021/), но библиография 8520484 печатает 245:275–296, тогда как PubMed — 247:648–669. Ссылка сохранена как библиографический контекст; полный первичный материал 7723021 в этом шаге не проверяли и provenance по совпадению цепей не переносили.

## Агрегация, условия и химия

- **CPAD_1818 / Ara-4:** Table 2 содержит сноску о сильной агрегации; текст на с. 1581 и Aggregation test на с. 1585 описывают концентрационную зависимость. Условия с независимым от концентрации CD найти не удалось; использован образец 10 µM. Это не доказанная нефибриллярная морфология.
- **CPAD_1770 / ComA-4:** концентрационная зависимость CD при pH 7; при pH 2.5 её не было. Именно pH 2.5 выбран для водного CD/NMR. Отсутствие такой зависимости не равно отрицательному amyloid_fibrils.
- **ComA-5** тоже имеет концентрационную зависимость, но не входит в эти 12. **p21 helix 1**, описанный как агрегирующий с β-sheet CD, не является целевым p21-B / CPAD_1772. Его результат не переносился.
- Водный CD для подтверждённых целевых ComA/Ara: 500 µM, 5 mM phosphate, 5 °C, pH 7; исключения — ComA-4 при pH 2.5 и Ara-4 при 10 µM. В 30% v/v TFE: 20 µM, pH 7, 5 °C, 5 mM phosphate. Ветки записаны отдельно в `cd_condition_context`; поля несуществующего амилоидного опыта остаются NULL.
- Для новых пептидов описаны Fmoc/PyBOP, HPLC >98%, проверка состава и массы. Для ComA-4 прямо сказано, что концы химически не защищены: n/c=`free`. Для остальных точная форма концов не объявлена подтверждённой. `seq_effective=NULL` сохранена; полная химия не достроена предположениями.
- **Ни одного фибриллярного окна:** 3 h расщепления смолы и 200/80 ms смешивания NMR не являются инкубацией. Общее утверждение о растворимости и отсутствии массивной агрегации не отменяет оговорок об ассоциации и Ara-4. Отдельный отрицательный морфологический результат или описание осадка для целевых строк не предъявлены.

## Граф и неизменность

Перепроверены 24 строки прежнего контекстного аудита — 12 записей × 2 контура: известных путей к когорте 30 нет, но `no_overlap_certified=false` и `assayed_graph_complete=false`. Это не 12 доказанных независимых групп. Ссылка на прежнюю сравнительную работу — дополнительный контекст, не автоматический источник опыта или доказательство независимости. Повторный граф по неподтверждённым effective-цепям не строился; новых групп 0.

Проверены SHA {summary['frozen_review_files']} файлов прошлых пакетов, 48 файлов кода/конфигурации и 21 файла выпуска AmyloDB; README не изменён. Когорта 30 (25/5), `training_ready=false`, `model_fit_performed=false`.

Общий итог пяти priority 1 и этого хвоста: 178 записей, 164 DEFER/предложения DEFER, 14 предложений исключения (2 AChE + 12 текущих), 0 допусков. Старый SUMMARY_013_PRIORITY1.md не переписан. Полный 013 ещё не завершён: следующий запрошенный хвост — 14691246; также остаются 10805776 и 16537488.
'''
 (o/'REPORT_STEP6.md').write_text(report)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();build(a.output)
