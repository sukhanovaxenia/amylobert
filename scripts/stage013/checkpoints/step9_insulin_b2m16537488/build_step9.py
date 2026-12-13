"""Deterministic source audit. No model fitting, relabelling or cohort mutation."""
from pathlib import Path
import argparse,collections,copy,csv,json,re
D=Path(__file__).resolve().parents[4]/'data/reviews/013/step9_insulin_b2m16537488'
GENERATED=['primary_si_table2.json','primary_si_table3.json','primary_si_table3.tsv','sequence_crosswalk.tsv','proposed_passport_updates.json','record_audit.tsv','graph_context_audit.tsv','method_window_audit.json','summary.json','stage013_latest_record_status.tsv','stage013_checkpoint_inventory.tsv','REPORT_STEP9.md','SUMMARY_013.md']
def read(n):return json.loads((D/n).read_text())
def dump(out,n,obj):(out/n).write_text(json.dumps(obj,ensure_ascii=False,sort_keys=True,indent=2,allow_nan=False)+'\n')
def tsv(out,n,rows):
 keys=list(rows[0])
 with (out/n).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=keys,delimiter='\t',lineterminator='\n');w.writeheader()
  for row in rows:
   w.writerow({k:('NULL' if v is None else json.dumps(v,ensure_ascii=False,sort_keys=True) if isinstance(v,(dict,list,bool)) else v) for k,v in row.items()})
def parse_tables():
 two=[]
 for rowno,line in enumerate((D/'sources/si-table2-capture.txt').read_text().splitlines(),1):
  for colno,cell in enumerate(line.split('|'),1):
   label,seq=cell.split(':',1)
   two.append(dict(table2_row=rowno,table2_col=colno,source_label_raw=cell,peptide_label=label.strip(),sequence=seq.strip()))
 byseq={r['sequence']:r for r in two};three=[]
 keys=['source_label_raw','precipitate_40d_raw','CR_raw','ThT_raw','screened_grids_raw','ppt_morphology_raw','fibrils_raw','crystals_raw']
 for i,line in enumerate((D/'sources/si-table3-capture.txt').read_text().splitlines(),1):
  cells=line.split('|');assert len(cells)==8
  r=dict(zip(keys,cells));seq=cells[0].split(':',1)[1].strip();t=byseq[seq]
  r.update(table3_row=i,sequence=seq,table2_label=t['source_label_raw'],table2_row=t['table2_row'],table2_col=t['table2_col'],family='B2M' if t['peptide_label'].startswith('b2m') else 'INS',parent_accession_context='P61769' if t['peptide_label'].startswith('b2m') else 'P01308',screened_grid_count=r['screened_grids_raw'].count('√'),source_label_discrepancy='Table3 omits insulin B position1' if t['source_label_raw']=='IB1:FVNQHL' else None,em_sample_age=None,em_sample_age_status='not_explicitly_linked',n_terminus=None,c_terminus=None,seq_effective=None)
  r['morphology_interpretation']=('fibril_text_with_blank_Fibrils_column_ambiguous' if 'Ribbons and fibrils' in r['ppt_morphology_raw'] else 'explicit_fibril_or_needle_column' if r['fibrils_raw'] or r['crystals_raw'] else 'dash_ppt_morphology_not_explicit_absence' if r['ppt_morphology_raw']=='-' else 'other_ppt_morphology_blank_Fibrils_column')
  r['negative_direct_endpoint_verified']=False
  r['blank_cells_are_explicit_negatives']=False
  three.append(r)
 assert len(two)==len(three)==len(byseq)==60
 return two,three
def build(out):
 out.mkdir(parents=True,exist_ok=True)
 two,three=parse_tables();si={r['sequence']:r for r in three}
 old=read('sources/step7-proposed-passports.json');byseq=collections.defaultdict(list)
 for r in old:byseq[r['sequence']].append(r['record_id'])
 with (D/'sources/step7-sequence-crosswalk.tsv').open() as f:prev={r['sequence']:r for r in csv.DictReader(f,delimiter='\t')}
 oldmatch={s for s,r in prev.items() if int(r['primary_cell_count'])>0};matched=set(byseq)&set(si);remaining=set(byseq)-oldmatch-matched
 assert not oldmatch&matched
 protocol=dict(source_identifier='pmid:16537488',scope='source-level polymerization protocol, not a fully mapped catalogue chemical arm',material='synthetic peptides from human insulin or beta2-microglobulin',supplier='Celtek Bioscience Peptides, Nashville, TN',concentration_value=2,concentration_unit='mM',pH=2.5,temperature_C=37,buffer_salts='150 mM NaCl / 50 mM phosphate',agitation='shaking',seeding=None,n_terminus=None,c_terminus=None,purity=None,modifications=None,seq_effective=None,solution_volume_mL=1,aliquots=3,aliquots_prove_independent_biological_replicates=False,em_sample_age=None)
 windows=[dict(context='CR_ThT_sampling',raw='immediately after dissolution; 10–12 days; 40–45 days',scope='dye assays',transfer_to_negative_EM_window=False),dict(context='Table3_precipitate',raw='after 40 days incubation',scope='standalone precipitation header only; EM age not explicitly stated',transfer_to_negative_EM_window=False),dict(context='EM_grid_adhesion',raw='4 min',scope='grid preparation',transfer_to_negative_EM_window=False),dict(context='EM_uranyl_acetate',raw='1 min',scope='1% uranyl acetate staining',transfer_to_negative_EM_window=False),dict(context='CR_readout',raw='30 min at 37 C; CR buffer pH 7.4',scope='dye readout, not polymerization incubation',transfer_to_negative_EM_window=False),dict(context='ThT_readout',raw='immediate; Tris pH 8.0',scope='dye readout, not polymerization incubation',transfer_to_negative_EM_window=False),dict(context='Xray_needles',raw='crystallization-screen conditions',scope='needle preparations; do not transfer to common polymerization arm',transfer_to_negative_EM_window=False)]
 cross=[]
 for seq in sorted(byseq):
  r=si.get(seq);cross.append(dict(sequence=seq,record_ids=sorted(byseq[seq]),n_records=len(byseq[seq]),matched_14691246_Table1=seq in oldmatch,matched_16537488_SI=bool(r),combined_source_status='16537488_primary_SI_candidate' if r else '14691246_Table1_candidate_retained' if seq in oldmatch else 'not_mapped_in_either_primary_table',source_match_basis='16537487 explicit reference33 + Table2/3 exact sequence and row; catalogue chemical arm unresolved' if r else prev[seq]['reason'],table2_locator=f"row{r['table2_row']}:col{r['table2_col']}" if r else None,table3_row=r['table3_row'] if r else None,source_label_raw=r['source_label_raw'] if r else None,family=r['family'] if r else None,em_screened=bool(r),ppt_morphology_raw=r['ppt_morphology_raw'] if r else None,fibrils_raw=r['fibrils_raw'] if r else None,crystals_raw=r['crystals_raw'] if r else None,morphology_interpretation=r['morphology_interpretation'] if r else None,step9_negative_EM_age=None,prior_14691246_candidate_window=prev[seq]['candidate_negative_window'] if seq in oldmatch else None,catalogue_arm_assignment_verified=False))
 updates=[]
 for r0 in old:
  r=copy.deepcopy(r0);v=si.get(r['sequence']);r['step9_primary_SI_candidate_verified']=bool(v)
  r['step9_review_status']='primary_SI_candidate_context_added' if v else 'prior_checkpoint_evidence_retained'
  r['step9_candidate_evidence']=None
  if v:
   r.update(candidate_experimental_source='pmid:16537488',primary_table_sequence_match_verified=True,primary_match_basis='16537487 explicit reference33 plus exact primary Table2/3 row; no sequence-only source inference',family_context=v['family'],source_access_status='full_main_PDF_HTML_and_SI_Tables2_3_read',source_row_locator=[f"16537488 SI Table2 r{v['table2_row']} c{v['table2_col']}",f"SI Table3 data row{v['table3_row']}: {v['source_label_raw']}"],source_row_status='primary_SI_row_verified_catalogue_chemical_arm_unresolved',verification_status='primary_EM_screen_audited; negative_passport_incomplete',blocking_reasons=['catalogue_to_primary_chemical_form_crosswalk_missing','N_C_terminal_chemistry_unspecified','negative_EM_sample_age_not_linked','121_vs91_compilation_membership_unresolved','complete_assayed_graph_missing'])
   r['blocking_reasons'].append('ribbons_fibrils_text_conflicts_with_blank_Fibrils_column' if 'ambiguous' in v['morphology_interpretation'] else 'blank_Fibrils_column_does_not_explicitly_define_absence')
   r['step9_candidate_evidence']=dict(si_row=v,polymerization_context=protocol,primary_EM_examined_verified=True,strict_negative_endpoint_verified=False,same_arm_negative_window_verified=False,catalogue_chemical_form_assignment_verified=False,crystals_not_equated_with_fibrils=True)
  updates.append(r)
 updates.sort(key=lambda r:r['record_id'])
 graph=[];matchedids={r['record_id'] for r in updates if r['step9_primary_SI_candidate_verified']}
 for r in read('sources/context_path_witnesses.json'):
  rid=r['node_id'].split(':')[-1]
  graph.append(dict(record_id=rid,contour=r['contour'],primary_SI_matched=rid in matchedids,path=json.loads(r['context_path_to_development']),edge_reasons=json.loads(r['edge_reasons']),known_context_overlap=True,independence_certified=False,provenance_transferred=False,alignment_edge_created=False,interpretation='Frozen012 contextual dependency, not new verified experimental homology graph'))
 latest={};inventory=[]
 for step in read('sources/previous-eight-checkpoints.json'):
  rr=step['records'];excluded=sum(str(r['proposed_decision']).startswith('EXCLUDE_') for r in rr)
  inventory.append(dict(checkpoint=step['checkpoint'],record_review_events=len(rr),new_unique_records=sum(r['record_id'] not in latest for r in rr),proposed_exclusions=excluded,admissions=0,source_review_completed=True,evidence_complete=False))
  for r in rr:latest[r['record_id']]=dict(record_id=r['record_id'],sequence=r['sequence'],latest_checkpoint=step['checkpoint'],proposed_decision=r['proposed_decision'],decision_applied=False,pilot_admissible=False,latest_source_evidence=None)
 inventory.append(dict(checkpoint='step9_insulin_b2m16537488',record_review_events=len(updates),new_unique_records=0,proposed_exclusions=0,admissions=0,source_review_completed=True,evidence_complete=False))
 for r in updates:
  latest[r['record_id']].update(latest_checkpoint='step9_insulin_b2m16537488',proposed_decision=r['proposed_decision'],latest_source_evidence=r['candidate_experimental_source'])
 ex=sum(r['proposed_decision'].startswith('EXCLUDE_') for r in latest.values())
 b=read('baseline.json')
 s=dict(records_reviewed=len(updates),unique_sequences=len(byseq),primary_SI_sequences=len(si),primary_hexamers=sum(len(s)==6 for s in si),primary_pentamers=sum(len(s)==5 for s in si),matched_sequences=len(matched),matched_catalogue_records=len(matchedids),matched_INS_sequences=sum(si[x]['family']=='INS' for x in matched),matched_B2M_sequences=sum(si[x]['family']=='B2M' for x in matched),previous_14691246_matches=len(oldmatch),combined_primary_matches=len(oldmatch|matched),remaining_unmapped_sequences=sorted(remaining),remaining_unmapped_count=len(remaining),morphology_classes=dict(sorted(collections.Counter(si[x]['morphology_interpretation'] for x in matched).items())),ribbons_fibrils_ambiguous_sequences=sorted(x for x in matched if 'Ribbons and fibrils' in si[x]['ppt_morphology_raw']),source_SI_read=True,negative_EM_sample_age=None,terminal_chemistry_verified=False,proposed_defer=242,new_admissions=0,new_independent_groups=0,decisions_applied=False,cohort_experiments=30,positive=25,conditional_negative=5,training_ready=False,model_fit_performed=False,prior_packages_modified=False,graph_context_rows=len(graph),matched_graph_context_rows=sum(r['primary_SI_matched'] for r in graph),frozen_review_files=len(b['frozen_review_files_sha256']),frozen_code_config_files=len(b['code_config_sha256']),frozen_release_files=len(b['release_sha256']),stage013_subject_checks_completed=9,stage013_review_pass_complete=True,stage013_evidence_complete=False,all_nine_steps_unique_records=len(latest),all_nine_steps_defer=len(latest)-ex,all_nine_steps_proposed_exclusions=ex,review_event_count=sum(r['record_review_events'] for r in inventory),stage012_resolved_queue_records=573,stage012_records_not_targeted_in013=573-len(latest))
 dump(out,'primary_si_table2.json',two);dump(out,'primary_si_table3.json',three);tsv(out,'primary_si_table3.tsv',three)
 tsv(out,'sequence_crosswalk.tsv',cross);dump(out,'proposed_passport_updates.json',updates)
 tsv(out,'record_audit.tsv',[{k:r[k] for k in ['record_id','sequence','source_db','candidate_experimental_source','step9_primary_SI_candidate_verified','source_row_locator','blocking_reasons','negative_direct_endpoint_verified','observation_window','seq_effective','proposed_decision','decision_applied','pilot_admissible']} for r in updates])
 tsv(out,'graph_context_audit.tsv',graph);dump(out,'method_window_audit.json',windows);dump(out,'summary.json',s)
 tsv(out,'stage013_latest_record_status.tsv',[latest[k] for k in sorted(latest)]);tsv(out,'stage013_checkpoint_inventory.tsv',inventory)
 (out/'REPORT_STEP9.md').write_text(readable(report(s)))
 (out/'SUMMARY_013.md').write_text(readable(stage_report(s,inventory)))
def readable(text):
 text=re.sub(r'([А-Яа-яЁё])(\d)',r'\1 \2',text)
 text=re.sub(r'(\d)([А-Яа-яЁё])',r'\1 \2',text)
 text=re.sub(r'([А-Яа-яЁё])([A-Za-z])',r'\1 \2',text)
 text=re.sub(r'([A-Za-z])([А-Яа-яЁё])',r'\1 \2',text)
 text=re.sub(r'([;,:])(?=[А-Яа-яЁё])',r'\1 ',text)
 text=re.sub(r'(?<=[А-Яа-яЁё])\(', ' (',text)
 return text
def report(s):
 return f'''# 013.9 — PMID 16537488: первичный скрининг INS / β2m

Дата: 2026-12-13. Все решения — предложения, без применения. Новых допусков: 0. Когорта 30 (25/5), training_ready=false, model_fit_performed=false.

## Источники и доступ

Прочитаны [полный текст PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC1449649/), оригинальный четырёхстраничный [PDF авторской лаборатории](https://eisenberglab.mbi.ucla.edu/Reprints/242%20Ivanova%2C%20Systematic%20Screen%2C%20PNAS%202006.pdf) и [SI Tables 2–3](https://pmc.ncbi.nlm.nih.gov/articles/instance/1449649/bin/pnas_0511298103_index.html). Table1 (с.4080) дополнительно прочитана на изображении PDF. SI открыт через браузер: сохранены все 60 строк Table3 и 60 ячеек Table2 как снимки текста ячеек, а не оригинальный HTML. Командная загрузка SI дала HTML подготовки скачивания; он сохранён только как журнал ограничения и не использован как источник. Метаданные заголовков и метода захвата — sources/si_capture_metadata.json.

## Сопоставление последовательностей

Первичный набор: 60 пептидов — 59 гексамеров и GIVEQ длиной5; 17 фрагментов инсулина и43 β2m. Ссылка33 из компиляции16537487 явно ведёт к этой статье; только внутри этого установленного маршрута сверены строки первичных таблиц. Это не восстановление provenance по одному совпадению короткой цепи.

Из73 цепей, не сопоставленных с Table1/14691246 в013.7, **50** найдены в обеих SI-таблицах: **13 INS +37 B2M**, то есть **100 каталожных записей** (50 пар CPAD/WALTZ). Все9 ранее отмеченных цепей Table1 входят сюда. Совместно с013.7:48+50=98 из121 цепи,196 из242 строк. Ещё23 цепи (46 записей) не сопоставлены с этими двумя первичными таблицами. Полная таблица121 цепи — sequence_crosswalk.tsv. Соответствие аминокислотной строки не подтверждает тождество химической формы и ветви каталога.

Оставшиеся цепи: {', '.join(s['remaining_unmapped_sequences'])}.

Вне этой очереди121 находятся8 положительных по авторскому критерию гексамеров (LYQLEN,LVEALY,VEALYL,KDWSFY,FYLLYY,LLYYTE,NHVTLS,KIVKWD), LSFSKD и пентамер GIVEQ. Поэтому51 неположительный гексамер первичного набора —50 найденных здесь +LSFSKD; это арифметическое согласование поднабора, не разрешение общего расхождения121/91 и не51 допуск. LSFSKD уже рассматривался отдельно в009/010 и не пересчитывается здесь.

В Table3 FVNQHL обозначен IB:FVNQHL, тогда как Table2 — IB1:FVNQHL. Исходные подписи сохранены; положение не исправлено молча. Все50 совпадений указаны с координатами Table2/3.

## EM, неоднозначность морфологии и окно

Для всех50 есть число просмотренных TEM-сеток (1–4) и строка результатов. Это подтверждает EM-скрининг, но не50 готовых отрицательных паспортов. √ означает число сеток, не положительный результат и не независимые биологические повторы. Авторский amyloid-like включает и фибриллы, и игольчатые микрокристаллы; эти исходы не отождествлены.

**HLVEAL, IQRTPK, DIEVDL**: в колонке Ppt morphology указаны ленты и фибриллы, при пустых Fibrils/Crystals. Все6 каталожных строк помечены как неоднозначные: это нельзя считать отсутствием агрегации, но и нельзя автоматически переклассифицировать в подтверждённые amyloid_fibrils без уточнения структуры/критерия автора.

Для41 другой цепи описана неспецифическая морфология осадка (аморфная, зернистая и т.п.), для6 стоит дефис: GSHLVE, ERGFFY, FFYTPK, FYTPKT, QPKIVK, VKWDRD. Пустая Fibrils не получила значения «прямо доказано отсутствие»; дефис, пустая ячейка и описание осадка сохранены раздельно. ThT-плюсы у WSFYLL и YYTEFT не превращены в положительный морфологический endpoint.

**Точный возраст отрицательного EM не указан.** Заголовок «после40дней» относится к отдельной колонке осадка; EM имеет собственную группу колонок. 10–12 и40–45дней в Methods относятся к CR/ThT. Нельзя переносить ни эти интервалы, ни40дней осадка на отрицательное EM. Прилипание к сетке4min и окрашивание1min — подготовка образца, не инкубация. Отдельно сохранён аудит всех времён/буферов измерения.

## Химия и условия

Для первичного полимеризационного протокола подтверждены синтетические пептиды Celtek;2mM;150mMNaCl/50mMphosphate,pH2.5;37°C;shaking. 1mL разделён на3 части, что не доказывает3 независимых биологических повтора. N-/C-концы, кэпы, чистота и режим затравки явно не установлены; unknown не заменяется free/unseeded. seq_effective=NULL. Условия первичного протокола хранятся отдельно от неполного каталожного паспорта, без переноса в неподтверждённую химическую ветвь. pH7.4/8.0 из измерения CR/ThT и отдельные условия кристаллизации не заменяют pH2.5 сборки.

## Семейства, решение и проверки

Первичные семейства — INS иB2M; P01308/P61769 служат родительским контекстом каталога. Все242 строки уже имеют контекстный путь к когорте30 в обоих контурах (484 сохранённых пути); для100 совпавших строк это200 путей. Общая компиляция создаёт консервативные связи, а B2M дополнительно относится к известному родительскому/Ig-контексту. Например, INS/FVNQHL (CPAD_210) связан через общую компиляцию16537487 с CPAD_1026, затем по P61769 с C-150c73958d64cb3c. B2M/IQRTPK (CPAD_423) имеет прямой родительский контекстный путь к той же ветви. Для INS это не доказательство прямой гомологии с B2M. Это **не50 новых независимых групп**. Новый полный граф реально измеренных химических форм не сертифицирован; для6aa не создавались связи по выравниванию. Исторический контекстный граф не используется как источник опыта.

DEFER сохраняется для242 записей, включая48 ранее сопоставленных цепей: их свидетельства013.7 не потеряны. Для50 новых совпадений блокируют допуск неизвестное EM-окно, химия концов/каталожная ветвь и неоднозначность отрицательного исхода. Для23 остальных по-прежнему не установлен первичный ряд. Последовательности, метки, старые файлы и решения не изменены.

Защищены SHA {s['frozen_review_files']} файлов review,48 файлов кода/конфигураций,21 файл выпуска AmyloDB, исходная CPAD иREADME. Самопроверка дополнительно проверяет побайтовую воспроизводимость, разграничение пустых ячеек/дефисов/фибрилл, времён измерения иEM, сохранение прежних48 совпадений и дедупликацию итогов013. Команды — FIXATION_STEP9.md.
'''
def stage_report(s,inventory):
 lines=['# Итог предметного прохода этапа 013','', 'Дата:2026-12-13. Все9 согласованных предметных проверок выполнены. Это завершение текущего прохода по источникам, **не завершение доказательных паспортов и не допуск новых опытов**. Нерешённые вопросы перечислены ниже.','', '| Проверка | Строк в проверке | Новых уникальных строк | Итог |','|---|---:|---:|---|']
 for r in inventory:
  lines.append(f"| {r['checkpoint']} | {r['record_review_events']} | {r['new_unique_records']} | "+(f"{r['proposed_exclusions']} предложений исключения" if r['proposed_exclusions'] else 'DEFER')+' |')
 lines.extend(['',f"**{s['all_nine_steps_unique_records']} уникальных каталожных записей: {s['all_nine_steps_defer']} DEFER / предложений DEFER, {s['all_nine_steps_proposed_exclusions']} предложений исключения, 0 допусков.** 013.9 повторно проверяет242 строки из013.7; их нельзя прибавлять к436. Всего678 событий рассмотрения, не678 независимых записей. Из исходных573 строк публикационной очереди137 не были предметом этого целевого этапа. Это не утверждение, что вся очередь573 полностью проверена.", '', 'Предложения исключения:2 AChE (противоречие отрицательной каталожной метки описанным фибриллам) и12 из8520484 (исследование α-спиральности, а не отрицательный амилоидный опыт). Все decision_applied=false; исходные записи не переклассифицированы.', '', 'Оставшиеся доказательные ограничения:', '', '- Amylome/20133726: химическая форма и полный граф; RNLTKD требует собственного первичного подтверждения.','- AChE/18350169: применение предложения об исключении — отдельное решение; нельзя переносить ранние/кислые режимы на EM.','- Galectin-7/25172508: нет верифицированной отрицательной морфологии с окном для5 строк; дляF33–Q67 также химия концов.','- MYOC/24333014: нет точного окна AFM и химии концов; существующее семейство.','- WALTZ/20154676: разделение первичных/литературных серий и морфологических классов сохранено; отрицательные паспорта остаются неполными.','- 8520484: отрицательный амилоидный endpoint отсутствует в области работы; сравнительные цепи/расхождения требуют раннего источника, если исследовать материал дальше.','- 14691246/16537488:98 из121 цепи сопоставлены с первичными таблицами;23 ещё нет. Совпадение строки не закрывает химическую ветвь/121vs91. Самостоятельные SI14691246 остаются прежней границей доступа; новые SI16537488 доступны, но не дают датированного отрицательного EM.','- Tau/10805776: внутренний конфликт Table1/Fig5E дляCPAD_1505; локальные участкиK19 не равны полному измеренному конструкту; отрицательные окна коротких цепей не подтверждены.', '', 'Когорта разработки30(25/5), training_ready=false, model_fit_performed=false. Новых независимых отрицательных групп:0. Никакого обучения, подбора или оценки моделей. Общий граф известных химических форм не объявлен завершённым. README, старые пакеты/скрипты/конфигурации и выпуск AmyloDB не переписаны; данный итог добавлен отдельным локальным документом. Следующий научный шаг требует выбора между точечным закрытием перечисленных артефактов и разбором оставшихся137 записей, без повышения готовности модели.', '', 'Машиночитаемые итоги: stage013_latest_record_status.tsv (436 уникальных ID), stage013_checkpoint_inventory.tsv (9 проверок), summary.json. Источники каждой прежней проверки остаются в её неизменном пакете; последняя проверка — REPORT_STEP9.md.', ''])
 return '\n'.join(lines)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args()
 if a.output.resolve()==D.resolve():p.error('Refusing to overwrite the checkpoint; build in a separate directory')
 build(a.output)
