"""Deterministic primary-table audit. No training or changes to catalogue decisions."""
from pathlib import Path
import argparse,csv,json,collections
D=Path(__file__).resolve().parents[4]/'data/reviews/013/step7_stviie14691246'
GENERATED=['primary_table1_cells.json','primary_table1_cells.tsv','sequence_crosswalk.tsv','proposed_passport_updates.json','record_audit.tsv','si_scope_audit.json','protocol_reference_audit.json','graph_context_audit.tsv','summary.json','REPORT_STEP7.md']
AA=dict(zip('Gly Ala Val Ile Leu Met Ser Thr Tyr Trp Phe Asn Asp Gln Glu Lys Arg His Pro'.split(),'GAVILMSTYWFNDQEKRHP'))
def load(n):return json.loads((D/n).read_text())
def dump(o,n,v):(o/n).write_text(json.dumps(v,ensure_ascii=False,sort_keys=True,indent=2,allow_nan=False)+'\n')
def tsv(o,n,rows,fields):
 with (o/n).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields,delimiter='\t',lineterminator='\n');w.writeheader()
  for r in rows:
   w.writerow({k:('NULL' if r.get(k) is None else str(r[k]).lower() if isinstance(r[k],bool) else json.dumps(r[k],ensure_ascii=False,sort_keys=True) if isinstance(r[k],(list,dict)) else r[k]) for k in fields})
def primary():
 rows=[]
 for ri,c in enumerate(load('sources/table1_cells.json'),1):
  label=c[0];aa=AA[label[:3]]
  for pos in range(1,7):
   negative_acid=label.startswith(('Asp-','Glu-'));his_neutral=label.startswith('His0')
   base='STVIIT' if negative_acid and pos<6 else 'STVIIE'
   seq=base[:pos-1]+aa+base[pos:];em=c[2*pos];dagger='†' in em
   protected=negative_acid or label.startswith(('Lys+','Arg+','His+'))
   # The row His0 is not assigned a pH/terminal state explicitly by the footnote.
   # The last Asp/Glu position sentence also overlaps the neutral-side-chain rule.
   chemistry_ambiguous=his_neutral or (label.startswith(('Asp0','Glu0')) and pos==6)
   chem='unresolved_footnote_scope' if chemistry_ambiguous else ('both_protected' if protected else 'both_free')
   ph=None if chemistry_ambiguous else (7.4 if negative_acid or dagger else 2.6)
   rows.append(dict(primary_cell_id=f'14691246:T1:r{ri:02d}:p{pos}',source_pmid='14691246',source_row_label=label,position=pos,backbone=base,
    seq_primary=seq,sequence_length=6,cd_t0_raw=c[2*pos-1],em_sign_raw=em,em_sign=em.replace('†',''),
    negative_direct_endpoint_verified=em=='-',positive_fibrils_verified='+' in em,aggregation_absent_verified=False,amorphous_aggregates_verified=False,
    method='EM_visual_grid_inspection',observation_window_raw='1 month',observation_value=1,observation_unit='month',observation_days=None,
    arm_window_verified=True,negative_window='1 month' if em=='-' else None,endpoint_is_primary_author_tabulation=True,individual_negative_micrograph_available=False,
    pH=ph,pH_status='not_explicit_for_row' if chemistry_ambiguous else ('footnote_dagger_only_positive_at_pH7.4' if dagger else 'footnote_star'),
    chemistry_class=chem,n_terminus='free' if chem=='both_free' else 'protected_unspecified' if chem=='both_protected' else None,
    c_terminus='free' if chem=='both_free' else 'protected_unspecified' if chem=='both_protected' else None,
    seq_effective=seq if chem=='both_free' else None,
    cap_identity_context='reference8 defines both-protected examples as N-acetyl/C-amide; exact 2004 row synthesis form not independently specified' if protected else None,
    material='Fmoc synthetic peptide',purity='85-95 percent by HPLC and mass spectrometry',temperature_category='room_temperature',temperature_C=None,
    concentration_value=None,concentration_unit=None,buffer_salts=None,agitation=None,seeding=None,
    conditions_status='current Methods refers to12456886; branch-specific concentration/buffer not assigned',
    assay_control='STVIIE and other positive Table1 entries demonstrate fibril detection; no matched-grid positive control or detection limit specified',
    dagger=dagger,cd_distortion_marker='‡' in c[2*pos-1],family_context='STVIIE_STVIIT_designed_mutational_family',
    source_locator=f'Table1 row {label}, position{pos}; footnote*'+('; footnote†' if dagger else ''),
    is_independent_experiment_count=False))
 return rows
def build(o):
 o.mkdir(parents=True,exist_ok=True);cells=primary();prior=load('sources/prior-passports.json');seqs=sorted({r['sequence'] for r in prior})
 byseq={s:[c for c in cells if c['seq_primary']==s] for s in seqs}
 dump(o,'primary_table1_cells.json',cells)
 tsv(o,'primary_table1_cells.tsv',cells,['primary_cell_id','source_row_label','position','backbone','seq_primary','cd_t0_raw','em_sign_raw','negative_direct_endpoint_verified','pH','chemistry_class','n_terminus','c_terminus','seq_effective','observation_window_raw','temperature_category','concentration_value','buffer_salts','source_locator'])
 cross=[]
 for s in seqs:
  matched=byseq[s];rec=sorted([r['record_id'] for r in prior if r['sequence']==s])
  cross.append(dict(sequence=s,record_ids=rec,n_catalogue_records=len(rec),primary_cell_ids=[c['primary_cell_id'] for c in matched],primary_cell_count=len(matched),
   match_status='exact_primary_mutant_candidates_via_explicit_compilation_reference14' if matched else 'not_in_Table1_14691246',
   em_signs=[c['em_sign_raw'] for c in matched],pH_values=[c['pH'] for c in matched],chemistry_classes=[c['chemistry_class'] for c in matched],
   candidate_negative_window='1 month' if matched else None,catalogue_arm_assignment_verified=False,
   reason='Citation path exists; exact mutant is tabulated, but compilation/catalogue chemical-form assignment remains unresolved' if matched else 'No Table1 cell yields this chain after backbone/footnote corrections; do not borrow its endpoint/window',
   family_context='STVIIE_STVIIT_designed_mutational_family' if matched else None))
 tsv(o,'sequence_crosswalk.tsv',cross,list(cross[0]))
 records=[]
 for r0 in sorted(prior,key=lambda r:r['record_id']):
  r=dict(r0);m=byseq[r['sequence']]
  r.update(proposed_decision='DEFER',decision_applied=False,label_changed=False,pilot_admissible=False,
   candidate_experimental_source='pmid:14691246' if m else None,candidate_primary_cell_ids=[c['primary_cell_id'] for c in m],
   primary_table_sequence_match_verified=bool(m),primary_negative_em_candidate_verified=bool(m),primary_negative_window_candidate='1 month' if m else None,
   primary_chemical_classes=[c['chemistry_class'] for c in m],primary_match_basis='existing16537487_reference14_plus_exact_Table1_mutant; not sequence-only provenance' if m else None,
   catalogue_arm_assignment_verified=False,source_row_and_label_verified=False,assayed_material_verified=False,negative_direct_endpoint_verified=False,
   arm_window_verified=False,seq_effective=None,n_terminus=None,c_terminus=None,observation_window=None,pH=None,concentration_value=None,concentration_unit=None,buffer_salts=None,temperature=None,agitation=None,seeding=None,
   source_access_status='14691246_and_reference8_full_HTML_read; SI_files_not_retrieved',source_row_status='primary_mutant_candidates_without_catalogue_arm_assignment' if m else 'no_Table1_correspondence',
   source_row_locator=[c['source_locator'] for c in m],verification_status='primary_table_audited; catalogue_DEFER_retained',
   blocking_reasons=(['catalogue_to_primary_chemical_form_crosswalk_missing','121_vs91_compilation_membership_unresolved','complete_assayed_graph_missing']+(['multiple_His_charge_states_and_His0_chemistry_unresolved'] if len(m)>1 else [])+(['protected_cap_identity_not_explicit_for_2004_row'] if m and m[0]['chemistry_class']=='both_protected' else [])) if m else ['not_in_primary_Table1','other_primary_series_required','chemical_form_unresolved','same_arm_negative_morphology_window_unverified'],
   known_context_overlap=True,no_overlap_in_both_contours_verified=False,new_independent_group_count=0,
   group_independence_checked='484 frozen012_cycle2 context rows checked; no new assayed graph certified',
   family_context='STVIIE_STVIIT_designed_mutational_family' if m else None,
   provenance_transferred_from_graph_or_sequence=False,graph_category='candidate_existing_group_or_bridge_context',
   conditions_status='primary-cell candidate evidence separate from catalogue passport; no transfer',conditions_without_imputation=True)
  records.append(r)
 dump(o,'proposed_passport_updates.json',records)
 tsv(o,'record_audit.tsv',records,['record_id','source_db','sequence','candidate_experimental_source','candidate_primary_cell_ids','primary_table_sequence_match_verified','primary_negative_em_candidate_verified','primary_negative_window_candidate','primary_chemical_classes','catalogue_arm_assignment_verified','negative_direct_endpoint_verified','arm_window_verified','proposed_decision','decision_applied','blocking_reasons'])
 si=[dict(resource='SI Tables5-13',scope='protein-database sequence-pattern scanning statistics',basis='main Methods Sequence Scanning of Protein Databases explicitly assigns Tables5-13',files_read=False,access='download_failed_HTML_challenge',negative_assay_evidence=False),
  dict(resource='SI Fig1',scope='STVII pentapeptide fibril morphology',basis='main Results points to SI Fig1',files_read=False,access='download_failed',negative_assay_evidence=False),
  dict(resource='SI Fig2A/B',scope='combinatorial mixtures, not defined individual hexapeptides',basis='main Experimental Validation: >2000 chains per mixture;20d at1mM then concentration~10mM and further1month',files_read=False,access='download_failed_HTML_challenge',negative_assay_evidence=False),
  dict(resource='SI Fig3A/B and legends',scope='pattern-derived peptides,3h at1mM,pH2.6; morphology described in main Results',basis='main Experimental Validation; cannot transfer3h or1mM to Table1',files_read=False,access='download_failed_HTML_challenge',negative_assay_evidence=False)]
 dump(o,'si_scope_audit.json',si)
 protocol=dict(current_source='14691246 Methods explicitly cites12456886 reference8 for preparation/CD/EM',reference_source='https://pmc.ncbi.nlm.nih.gov/articles/PMC138563/',
  reference_protocol=dict(buffers=['20mM glycine/HCl pH2.6','20mM sodium phosphate pH6.0','20mM sodium phosphate pH7.4','20mM KCl/NaOH pH12.5'],other_solutions=['water pH2.6','NaCl0.05,0.1,0.25,0.5,1.0M atpH2.6'],concentrations_uM=[50,200,500,1000],preparation='10min sonication then5min160100? see correction below',preparation_correct='10min sonication;5min at16100g centrifugation',incubation='room temperature',EM_grid_adsorption='1min',EM_stain='1percent w/v uranyl acetate',CD_measurement_temperature_C=25),
  row_transfer=False,why_no_single_concentration_or_buffer='multiple protocols in cited source; 2004Table1 does not identify a selected concentration/solution for each cell;1mM in2004 belongs to other experimental series',
  protected_termini_reference_definition='N-acetylation and C-amidation in12456886; reference describes both-protected, one-protected and free forms',
  reference8_sequences_also_in_unmatched_queue=['KTVIIT','KTVIVE','KTVIYE','KTVLIE'],reference8_catalogue_arm_assignment_verified=False,
  no_transfer_of_reference_times=True,not_incubation_times=['10min sonication','5min centrifugation','1min grid adsorption'],current_negative_window='1 month')
 protocol['reference_protocol'].pop('preparation')
 dump(o,'protocol_reference_audit.json',protocol)
 paths=load('sources/context_path_witnesses.json');graph=[]
 for r in paths:
  graph.append(dict(node_id=r['node_id'],contour=r['contour'],context_path=r['context_path_to_development'],edge_reasons=r['edge_reasons'],
   path_status='known_context_path_not_experimental_homology',independence_certified=False,provenance_transferred=False))
 tsv(o,'graph_context_audit.tsv',graph,list(graph[0]))
 b=load('baseline.json');matched=[c for c in cells if c['seq_primary'] in seqs];chem=collections.Counter(c['chemistry_class'] for c in matched)
 summary=dict(records_audited=242,unique_sequences=121,primary_table_cells=132,matched_sequences=len([s for s in seqs if byseq[s]]),matched_catalogue_records=sum(bool(byseq[r['sequence']]) for r in prior),matched_primary_cells=len(matched),matched_negative_cells=sum(c['negative_direct_endpoint_verified'] for c in matched),matched_positive_cells=sum(c['positive_fibrils_verified'] for c in matched),unmatched_sequences=sum(not byseq[s] for s in seqs),matched_cell_chemistry_counts=dict(chem),all_primary_negative_cells=sum(c['negative_direct_endpoint_verified'] for c in cells),
  histidine_dual_sequences=[s for s in seqs if len(byseq[s])>1],catalogue_arm_assignments_verified=0,new_admissions=0,new_independent_groups=0,proposed_defer=242,proposed_exclusions=0,decisions_applied=False,
  cohort_experiments=30,positive=25,conditional_negative=5,training_ready=False,model_fit_performed=False,prior_packages_modified=False,stage_complete=False,
  all_seven_steps_records=420,all_seven_steps_defer=406,all_seven_steps_proposed_exclusions=14,graph_context_rows=484,
  frozen_review_files=len(b['frozen_review_files_sha256']),frozen_code_config_files=len(b['code_config_sha256']),frozen_release_files=len(b['release_sha256']),
  full_main_text_read=True,SI_files_read=False,remaining_tails=['pmid:10805776','pmid:16537488'],unresolved_access_tail='14691246 standalone SI not downloaded; scope read through main text')
 dump(o,'summary.json',summary)
 groups=collections.defaultdict(list)
 for s in seqs:
  m=byseq[s]
  if not m:groups['Нет соответствия в Table1'].append(s)
  elif len(m)>1:groups['His: две зарядовые строки'].append(s)
  elif m[0]['chemistry_class']=='both_free':groups['Свободные концы, pH2.6'].append(s)
  else:groups['Оба конца защищены, pH2.6'].append(s)
 catalogue='\n\n'.join(f"**{k} ({len(v)} цепей):** "+', '.join(f'`{s}`' for s in v) for k,v in groups.items())
 report=f'''# 013.7 — первичная Table1 PMID14691246

Дата:2026-12-13. Когорта30(25/5) сохранена; training_ready=false, model_fit_performed=false. Это аудит первичной таблицы и кандидатов соответствия, не применение допуска.

## Результат сопоставления

Из121 уникальной цепи/242 строк очереди16537487 найдены **48 цепей/96 каталожных строк**, соответствующих **53 ячейкам Table1** после применения сносок. Во всех53 EM=`-`; положительных совпадений0. Это48 строк аминокислотного состава, а не96 опытов и не53 независимые группы. Пять His-вариантов имеют по две строки. Остальные73 цепи/146 записей не получаются из этой таблицы; их не объявляем ни положительными, ни отрицательными по14691246.

Все242 исходных DEFER сохранены. Для96 строк устранён пробел «нет первичного табулированного EM/window кандидата», но не закрыта принадлежность каталожной записи к конкретной химической форме/ветви. `primary_negative_em_candidate_verified=true` не равен `negative_direct_endpoint_verified` паспорта. Отдельная таблица primary_table1_cells содержит доказательства уровня первичной ветви.

## Источники и предел доступа

López de la Paz & Serrano, PNAS101:87–92; DOI10.1073/pnas.2634884100, PMID14691246. Прочитан и сохранён [полный HTML](https://pmc.ncbi.nlm.nih.gov/articles/PMC314143/), Table1 и сноски независимо сверены через браузер. Сохранены исходный HTML, читаемый текст и132 ячейки; диагональные записи исходногоSTVIIE повторяются и не считаются отдельными экспериментами.

Метод приготовления явно отсылает к reference8: [López de la Paz et al.,2002; PMID12456886](https://pmc.ncbi.nlm.nih.gov/articles/PMC138563/). Прочитаны его Methods и Table1. Там перечислены50/200/500/1000µM, разные буферы, вода и солевые растворы. В2004 не указан выбор для каждой ячейки, поэтому концентрация/буфер остаютсяNULL. Время подготовки сетки1min и температура записиCD25°C не переносятся в инкубацию.

Отдельные PDF/HTML SI и основной PDF получить не удалось: издатель403/тайм-аут, PMC вместо файлов отдаётHTML проверки доступа; браузерная загрузка также не завершилась. Они **не отмечены прочитанными**. Основной текст сам описывает назначениеSI: Tables5–13 — поиск мотивов в белковых базах; Fig1 —STVII; Fig2 —многокомпонентные библиотеки; Fig3 —иной набор при3h/1mM. Их данные не переносятся вTable1. Отсутствие доступа не равно отсутствию данных; повторная проверка оригиналовSI остаётся техническим хвостом.

## Endpoint, окно, химия

Авторы оценивают фибриллы визуальным просмотромEM-сеток. Минус означает отсутствие обнаруженных фибрилл через **1month**, а не отсутствие любых агрегатов. Индивидуальные отрицательные микрофотографии каждой ячейки не представлены в основной таблице; это прямой авторский табулированный результатEM. Число полей/повторов и количественный предел обнаружения не заданы. Положительные строки дают внутрисерийный контроль обнаружения, но не доказывают парный контроль каждой сетки.

33 совпавшие ячейки имеют свободные концы иpH2.6;15 —положительно заряженныеK/R/His, оба конца защищены,pH2.6;5 —His0 с недоопределёнными по сноске концами/pH. Для защищённых форм точныеAc/amide-концы известны как контекстreference8, но не назначаются автоматически каждой форме2004. `seq_effective` таких ветвейNULL, базовая цепь сохранена отдельно. Fmoc-синтез, чистота85–95% поHPLC/MS; инкубацияroom temperature без вымышленного25°C.

Asp−/Glu− в позициях1–5 построены на**STVIIT**, защищённые концы,pH7.4. Например, отрицательныеSTD I I T / STV D I T / STVI D T (без пробелов) не равны каталожнымSTDIIE/STVDIE/STVIDE: последние совпали только сAsp0,pH2.6. АналогичноSTVIEE совпадает сGlu0, а не сGlu−STVIET. Фраза о позиции6 пересекается с правиломAsp0/Glu0: отмечена неоднозначность этих двух положительных ячеек; целевые48 цепей она не затрагивает.

Сноска† уGly6 иTrp3 означает положительный результат только приpH7.4; это не сноска‡ о формеCD-спектра. Эти положительные контроли не входят в целевые121. CD вt=0 не подменяетEM вt=1month. Отдельной категории аморфных агрегатов для целевых53 ячеекTable1 нет; такую морфологию не приписываем.

## Полный перечень соответствий

{catalogue}

## Почему48 не закрывают расхождение121/91

В замороженном аудите компиляции16537487 указанSTVIIE-набор56positive/38negative с исключением защищённых концов. Поэтому15 защищённых совпадений и5His-двойников требуют построчной сверкиSI компиляции/исходного каталога. Нельзя объявить33+5 автоматически теми38: дляHis0 химия не установлена. Нельзя также объявлять48−38=10 ошибочными метками без этого crosswalk. Явная цепочка16537487→reference14→14691246 позволяет искать первичные ячейки; она не разрешает переносить результат только по совпадению6меров.

Четыре из73 несовпавших цепей(KTVIIT,KTVIVE,KTVIYE,KTVLIE) встречаются вTable1 reference8/12456886. Здесь отмечен этот отдельный первичный контекст; условия/исходы2002 не перенесены в паспорта2004.

## Граф и решения

Сверены484 сохранённых пути(242×2контура). Все242 имеют контекстный путь ккогорте30. Например,CPAD_1000→CPAD_1026 по общей компиляции16537487→C-150c73958d64cb3c по родителюP61769. Это **связь через компиляцию/родителя**, не доказанная гомологияSTVIIE сβ2m. Сами48 найденных цепей относятся к одной явной мутационной серииSTVIIE/STVIIT, но её нельзя называть48 независимыми группами. Новый окончательный граф исследованных химических форм не строился и независимость не сертифицирована.

Итог семи шагов:420 уникальных каталожных строк охвачены аудитом,406 DEFER/предложенийDEFER,14 предложений исключения,0 допусков. Это число охваченных строк, не число полностью верифицированных первичных опытов. Прежние пакеты,617 файлов проверок,48 кодов/конфигов,21 файл выпуска иREADME неизменны. Остальные согласованные предметные хвосты:10805776 и16537488; самостоятельныеSI14691246 сохраняются как ограничение доступа.
'''
 (o/'REPORT_STEP7.md').write_text(report)
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--output',type=Path,required=True);a=ap.parse_args()
 if a.output.resolve()==D:raise SystemExit('Use a new output directory; do not overwrite a frozen checkpoint')
 build(a.output)
