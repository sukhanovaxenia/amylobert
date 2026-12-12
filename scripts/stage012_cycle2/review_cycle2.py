"""Reconcile templates and audit all remaining records without admissions or fitting."""
import argparse
import collections
import json
from pathlib import Path
from common_cycle2 import ROOT, PACKAGE, read, dump, emit, sha, tsv, verify
from graph_cycle2 import build_graph

GATES = ('source_row_and_label_verified','assayed_material_verified',
         'negative_direct_endpoint_verified','arm_window_verified',
         'conditions_without_imputation','no_overlap_in_both_contours_verified')

def eligible(row):
    return all(row.get(k) is True for k in GATES) and not row.get('source_label_conflict',False)

def key(row):
    return row['source_db'],row['record_id']

def templates(project):
    """Require exact identity with the frozen queue, not merely matching strings."""
    inputs=PACKAGE/'input/templates'
    r=tsv(inputs/'cycle2_012_record_passports_template_303rows.tsv')
    old=read(project/'data/reviews/012/results/record_passports.json')
    queue=[x for x in read(project/'data/reviews/011/results/provenance_records.json') if x['provenance_status']=='resolved_source_or_assay_link']
    oldkeys={key(x) for x in old}; rkeys={key(x) for x in r}
    assert len(queue)==573 and len(old)==270 and len(r)==len(rkeys)==303
    assert not oldkeys&rkeys and oldkeys|rkeys=={key(x) for x in queue}
    lookup={key(x):x for x in queue}
    for x in r:
        q=lookup[key(x)]
        assert (x['sequence'],int(x['sequence_length']),x['source_identifier'])==(q['sequence'],q['sequence_length'],'pmid:'+q['source_pmid'])
        assert (x['catalogue_parent_context_only'] or None)==q['catalogue_parent_accessions_context_only']
    overview=tsv(inputs/'cycle2_012_remaining_22pmids_overview.tsv')
    assert len(overview)==22
    for b in overview:
        sub=[x for x in r if x['source_identifier']==b['source_identifier']]
        counts={'records':len(sub),'unique_sequences':len({x['sequence'] for x in sub}),
                'cpad_records':sum(x['source_db']=='CPAD' for x in sub),'waltz_db_records':sum(x['source_db']=='WALTZ-DB' for x in sub),
                'short_lt15':sum(int(x['sequence_length'])<15 for x in sub),'length15_49':sum(15<=int(x['sequence_length'])<50 for x in sub)}
        assert all(int(b[k])==v for k,v in counts.items())
    paired=tsv(inputs/'cycle2_012_remaining_paired_catalogue_rows.tsv')
    expected=[]
    for sid,seq in sorted({(x['source_identifier'],x['sequence']) for x in r}):
        sub=[x for x in r if x['source_identifier']==sid and x['sequence']==seq]
        if len(sub)==2:
            assert {x['source_db'] for x in sub}=={'CPAD','WALTZ-DB'}
            expected.append((sid,seq,next(x['record_id'] for x in sub if x['source_db']=='CPAD'),next(x['record_id'] for x in sub if x['source_db']=='WALTZ-DB')))
    assert sorted(expected)==sorted((x['source_identifier'],x['sequence'],x['CPAD'],x['WALTZ_DB']) for x in paired)
    assert len(paired)==66 and all(x['same_experiment_verified']=='False' for x in paired)
    branches=tsv(inputs/'cycle2_012_branch_journal_template_27buckets.tsv')
    assert len(branches)==27
    for b in branches:
        subset=[x['record_id'] for x in r if x['branch_id']==b['branch_id']]
        assert sorted(subset)==sorted(json.loads(b['record_ids'])) and len(subset)==int(b['records'])
        assert b['verified_experimental_arm']=='False'
    trackb=tsv(inputs/'cycle2_012_trackB_length15_49_batches_54rows.tsv')
    b_ids={x['source_identifier'] for x in overview if x['cycle2_track']=='Track_B_has_length15_49'}
    assert {key(x) for x in trackb}=={key(x) for x in r if x['source_identifier'] in b_ids} and len(trackb)==54
    for x in trackb:assert x==next(y for y in r if key(y)==key(x))
    checklist=tsv(inputs/'cycle2_012_checklist_pmid_20154676_91seqs.tsv')
    w=[x for x in r if x['source_identifier']=='pmid:20154676']
    assert len(checklist)==91 and {x['sequence'] for x in checklist}=={x['sequence'] for x in w}
    for c in checklist:
        sub=[x for x in w if x['sequence']==c['sequence']]
        assert int(c['length'])==len(c['sequence'])
        assert c['cpad_record_id']==next(x['record_id'] for x in sub if x['source_db']=='CPAD')
        assert c['wdb_record_id']==next((x['record_id'] for x in sub if x['source_db']=='WALTZ-DB'),'')
    return r,old,overview,paired,branches

def clean_template(row):
    result={}
    for k,v in row.items():
        if v in ['True','False']:v=v=='True'
        elif v=='':v=None
        elif k=='blocking_reasons':v=json.loads(v)
        elif k=='sequence_length':v=int(v)
        result[k]=v
    return result

def build(project,out):
    checked=verify(project)
    out.mkdir(parents=True,exist_ok=True)
    if list(out.iterdir()):raise ValueError('Output must be empty')
    raw,old,overview,paired,branches=templates(project)
    policy=read(ROOT/'configs/stage012_cycle2/review_policy.json')
    assert policy['training_ready'] is False and policy['automatic_admission'] is False and policy['model_fit_performed'] is False
    sources=read(PACKAGE/'input/source_reviews.json'); src={s['source_identifier']:s for s in sources}
    ann={key(a):a for a in read(PACKAGE/'input/row_annotations.json')}
    rows=[]
    for rawrow in raw:
        r=clean_template(rawrow);s=src[r['source_identifier']]
        r.update(source_access_status=s['review_depth'],primary_source_url=s['primary_url'],
                 source_review_note=s['evidence_summary_ru'],study_context=s['study_context'],
                 candidate_experimental_source=r['source_identifier'],full_text_read=s['full_text_read'],
                 exclusion_review_candidate=s['exclusion_review_candidate'],source_label_conflict=False,
                 original_template_branch_id=r['branch_id'],verified_experimental_arm=False,
                 measured_readout_window_verified=False,observation_window_scope=None,
                 required_next_evidence=s['next_evidence_needed'])
        if key(r) in ann:
            a=ann[key(r)]
            assert a['source_identifier']==r['source_identifier'] and a['expected_sequence']==r['sequence']
            r.update(a['fields'])
        r['source_pmid']=r['source_identifier'].split(':')[1]
        r['catalogue_parent_accessions_context_only']=r['catalogue_parent_context_only']
        r['verification_status']='partial_primary_source_review; DEFER' if s['full_text_read'] else 'abstract_review_only; DEFER'
        rows.append(r)
    overlap,gs=build_graph(project,rows,out,policy)
    om={(r['node_id'],r['contour']):r for r in overlap}
    for r in rows:
        n=r['source_db']+':'+r['record_id']
        views={c:om[n,c] for c in ['group_primary','group_conservative_ig']}
        r['known_context_overlap']=any(x['known_context_overlap'] for x in views.values())
        r['old_group_context']={c:x['old_group_ids'] for c,x in views.items()}
        r['group_independence_checked']='joint_context_graph_both_contours; incomplete_assayed_chemistry'
        r['graph_category']='candidate_existing_group_or_bridge_context' if r['known_context_overlap'] else 'defer_incomplete_independence_evidence'
        r['blocking_reasons']=[k for k in GATES if r.get(k) is not True]
        if not r['full_text_read']:r['blocking_reasons'].append('full_text_and_original_table_not_retrieved')
        if r['source_label_conflict']:r['blocking_reasons'].append('published_positive_mutant_context_requires_negative_branch_reconciliation')
        if r['known_context_overlap']:r['blocking_reasons'].append('known_context_path_to_development')
        r['admission_gates_pass']=eligible(r)
        assert not r['admission_gates_pass']
        r['decision']='DEFER';r['pilot_admissible']=False
    emit(out,'record_passports',rows)
    emit(out,'source_reviews',sources)
    emit(out,'source_access_log',read(PACKAGE/'input/source_access_log.json'))
    emit(out,'paired_catalogue_rows',[{**r,'same_experiment_verified':False} for r in paired])
    wcheck=[]
    for seq in sorted({r['sequence'] for r in rows if r['source_identifier']=='pmid:20154676'}):
        sub=[r for r in rows if r['source_identifier']=='pmid:20154676' and r['sequence']==seq]
        wcheck.append({'source_identifier':'pmid:20154676','sequence':seq,'record_ids':[r['record_id'] for r in sub],
                       'source_row_and_label_verified':all(r['source_row_and_label_verified'] for r in sub),
                       'assayed_material_verified':all(r['assayed_material_verified'] for r in sub),
                       'negative_direct_endpoint_verified':all(r['negative_direct_endpoint_verified'] for r in sub),
                       'arm_window_verified':all(r['arm_window_verified'] for r in sub),
                       'required_next_evidence':'SI exact row, original experimental versus compiled series, chemistry, negative morphology and its window; no cross-database experimental deduplication'})
    emit(out,'checklist_pmid_20154676',wcheck)
    emit(out,'record_status_changes',[{'source_db':r['source_db'],'record_id':r['record_id'],
        'before':'unreviewed_bucket','after':r['verification_status'],'decision':'DEFER',
        'negative_direct_endpoint_verified':r['negative_direct_endpoint_verified'],'blocking_reasons':r['blocking_reasons']} for r in rows])
    bjournal=[]
    for b in branches:
        sub=[r for r in rows if r['original_template_branch_id']==b['branch_id']]
        bjournal.append({'branch_id':b['branch_id'],'records':len(sub),'record_ids':[r['record_id'] for r in sub],
                         'located_review_subseries':sorted({r['branch_id'] for r in sub}),'verified_experimental_arm':False,
                         'required_review':json.loads(b['required_review']),
                         'status':'partially_reviewed_bucket; not a verified single experiment',
                         'direct_negative_records':sum(r['negative_direct_endpoint_verified'] for r in sub),
                         'blocking_reasons':sorted({x for r in sub for x in r['blocking_reasons']})})
    emit(out,'branch_journal',bjournal)
    emit(out,'priority_followup',sorted([{'source_identifier':s['source_identifier'],'records':sum(r['source_identifier']==s['source_identifier'] for r in rows),
        'priority':1 if s['source_identifier'] in ['pmid:20133726','pmid:24333014','pmid:18350169','pmid:20154676','pmid:25172508'] else 2,
        'task':s['evidence_summary_ru'],'source_url':s['primary_url']} for s in sources],key=lambda r:(r['priority'],r['source_identifier'])))
    emit(out,'combined_queue_index',[{'source_db':r['source_db'],'record_id':r['record_id'],'source_identifier':r['source_identifier'],
        'cycle':'1_frozen' if key(r) in {key(x) for x in old} else '2','decision':r['decision'],
        'passport_package':'012' if key(r) in {key(x) for x in old} else '012_cycle2'} for r in old+rows])
    tracks=[]
    for t in sorted({b['cycle2_track'] for b in overview}):
        ids={b['source_identifier'] for b in overview if b['cycle2_track']==t};rr=[r for r in rows if r['source_identifier'] in ids]
        tracks.append(dict(track=t,publications=len(ids),records=len(rr),unique_sequences=len({r['sequence'] for r in rr}),short_lt15=sum(r['sequence_length']<15 for r in rr),length15_49=sum(r['sequence_length']>=15 for r in rr)))
    emit(out,'track_summary',tracks)
    summary={'stage':'012_cycle2','records':len(rows),'unique_sequences':len({r['sequence'] for r in rows}),
             'publications':len(sources),'template_buckets':len(branches),'catalogue_pairs':len(paired),
             'combined_records':len(old)+len(rows),'main_text_publications':sum(s['full_text_read'] for s in sources),
             'abstract_only_publications':sum(not s['full_text_read'] for s in sources),
             'direct_negative_records':sum(r['negative_direct_endpoint_verified'] for r in rows),
             'explicit_chemistry_records':sum(r['assayed_material_verified'] for r in rows),
             'effective_known':sum(r['seq_effective'] is not None for r in rows),
             'negative_window_verified':sum(r['arm_window_verified'] for r in rows),
             'source_label_conflicts':sum(r['source_label_conflict'] for r in rows),
             'exclusion_review_candidates':sum(r['exclusion_review_candidate'] for r in rows),
             'admissions':0,'training_ready':False,'model_fit_performed':False,'frozen_checks':checked,'graph':gs}
    dump(out/'summary.json',summary)
    (out/'report.md').write_text(report(summary,rows,sources,tracks))
    return summary

def report(s,rows,sources,tracks):
    lines=['# 012 — второй цикл: самопроверка источников и паспортов','',
       'Проверены все 303 строки остатка и шесть шаблонов. Это завершённый проход по доступным материалам, а не завершённая верификация 22 полных текстов.',
       'Все 303 остаются DEFER; когорта 30 (25/5), training_ready=false и model_fit_performed=false сохранены. Первый цикл 012 не изменён.',
       '',f"Метаданные/abstract: 22 публикации; основные тексты и подписи: {s['main_text_publications']}; только abstract: {s['abstract_only_publications']}. Не полученный текст не означает отсутствия данных в нём.",
       '', '## Сверка очереди','',
       '| Трек | Публикаций | Записей | Уникальных цепей | <15 aa | 15–49 aa |','|---|---:|---:|---:|---:|---:|']
    lines += [f"| {t['track']} | {t['publications']} | {t['records']} | {t['unique_sequences']} | {t['short_lt15']} | {t['length15_49']} |" for t in tracks]
    lines += ['', 'Верны 13 публикаций/54 записи трека B, а не 14/56. В сумме 237 уникальных строк; 66 пар CPAD↔WALTZ не объявлены независимыми опытами. 27 исходных корзин сохранены с перечнем уточнённых локаторов. Вместе с первым циклом охвачены 573 каталожные записи; это не 573 подтверждённых опыта.',
      '', '## Первичные результаты','',
      'Amylome: три прямо названных отрицательных EM-пептида FERQHM/IHKAQN/ISMTTS (6 каталожных записей). RNLTKD остаётся без точной строки. Нужна Table S2 для химии и времени отрицательной микроскопии. Работа сочетает первичные опыты и вычислительный анализ; не помечена целиком компиляцией.',
      '', 'MYOC P2: отрицательная AFM Fig5c подтверждена; известны 500 µM, pH7.2, 36°C. Привязка времени AFM к 20 h/дополнительным 72 h ThT не установлена. Нельзя заменить её временем высушивания mica. По родителю Q99972 присутствует прежний MYOC-контекст, поэтому новый материал не равен новому семейству.',
      '', 'Galectin-7: четыре цепи явно записаны со свободными концами; только для них effective=raw обоснован химической формулой. Для Phe33-Gln67 effective не восстановлен автоматически. Пять строк имеют семидневный ThT-контекст, но отрицательная EM их препаратов не верифицирована. Положительные панели других пептидов не перенесены.',
      '', 'AChE: CPAD_1747/CPAD_1752 требуют сверки отрицательной ветви с исходной таблицей. Цепи согласуются с заменами E2/A и K14/A, для которых основной текст сообщает положительную фибриллярную EM. Изображение Fig1 с последовательностями не получено, точное сопоставление материала ещё не подтверждено; метки базы не изменены.',
      '', 'WALTZ/TANGO: происхождение источника известно, но экспериментальные серии, химия и смысл отрицательной метки отдельных строк не разрешены без SI. Короткие совпадения цепей не создают новую публикационную привязку.',
      '', '## Совместный граф','',
      f"{s['graph']['nodes']} узлов / {s['graph']['pairs']} пар; включены 342 прежних узла и все 303 новых строки. Два контура006 и все известные транзитивные пути сохранены. Контекстных пересечений новых строк: {s['graph']['candidate_overlap_rows_by_contour']}.",
      f"Новых уникальных задач выравнивания: {s['graph']['new_alignment_problems']}; неоднозначных пар по прохождению порогов: {s['graph']['ambiguous_pairs']}. Пороги006 не менялись; короткие цепи не объединяются по проценту сходства.",
      f"По всей очереди573 пересечения: {s['graph']['all573_overlap_rows_by_contour']}. context_path_witnesses.tsv содержит детерминированные пути и основания каждого ребра; паспорта первого цикла не переписаны.",
      'Общие PMID и каталожные родители — консервативные зависимости, не доказательство одного опыта или эволюционной гомологии. Обычная ссылка в библиографии не создаёт ребро. Неизвестная effective/химия и неполные серии контролей запрещают сертификат независимости даже для компонент без известного пути к когорте.',
      '', '## Что осталось получить','']
    for a in sources:
        lines += [f"- **{a['source_identifier']}** ({a['review_depth']}): {a['evidence_summary_ru']} [Источник]({a['primary_url']})"]
    lines += ['', '## Контроль границ','',
      f"Проверены SHA {s['frozen_checks']['frozen_review_files']} файлов003–012, {s['frozen_checks']['old_code_files']} прежних файлов кода/конфигурации и {s['frozen_checks']['release_files']} файлов выпуска. Исторический README проверяется по сохранённому снимку.",
      'Ни обучения, ни оценивания моделей, ни изменения предыдущих решений или публикации не было. Выводы и тесты — самопроверка, не независимое ревью. Таблицы/JSON хранят NULL для неустановленных условий; известные ThT-окна имеют отдельный scope и не проходят гейт отрицательной морфологии.',
      'Следующий шаг — научная проверка точных отрицательных ветвей, прежде всего SI WALTZ/Amylome, происхождения AChE-меток и образца MYOC Fig5c; никакого автоматического допуска по результатам этого пакета.','']
    return '\n'.join(lines)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--project',type=Path,default=ROOT);p.add_argument('--out',type=Path,required=True)
    args=p.parse_args();print(json.dumps(build(args.project,args.out),ensure_ascii=False,sort_keys=True))
