"""Recover explicit local source keys; sequence/parent similarity never establishes provenance."""
import argparse
import collections
import gzip
import itertools
import json
import re
import sqlite3
from pathlib import Path
from common_011 import ROOT, PACKAGE, read, sha, dump, tsv, emit, verify

RECORD_TOKEN=re.compile(r'(?<![A-Za-z0-9_])(?:CPAD_\d+|AL_\d+|WDB_[A-Z]+_\d+)(?![A-Za-z0-9_])')


def key(row):return row['source_db'],row['record_id']


def identifiers(value):
    """Parse explicit identifiers only, never extract arbitrary numbers from prose."""
    value=(value or '').strip()
    if re.fullmatch(r'\d{6,9}(?:\s*[,;|]\s*\d{6,9})*',value):
        return sorted({'pmid:'+x for x in re.findall(r'\d{6,9}',value)})
    match=re.fullmatch(r'(?:PMID:\s*|https?://pubmed\.ncbi\.nlm\.nih\.gov/)(\d{6,9})/?',value,re.I)
    if match:return ['pmid:'+match[1]]
    doi=re.fullmatch(r'(?:https?://(?:dx\.)?doi\.org/|doi:\s*)?(10\.\d{4,9}/\S+)',value,re.I)
    return ['doi:'+doi[1].lower()] if doi else []


def resolve(direct_evidence, observation_links=()):
    """Resolve only explicit record-scoped evidence; retain competing citations."""
    accepted=[e for e in direct_evidence if e['basis']=='explicit_record_source_field']
    refs=sorted({ref for e in accepted for ref in identifiers(e['raw_value'])})
    verified_obs=sorted({e['observation_id'] for e in observation_links if e['basis']=='explicit_record_observation_key'})
    if len(refs)==1 or (not refs and len(verified_obs)==1):status='resolved_source_or_assay_link'
    elif len(refs)>1 or len(verified_obs)>1:status='ambiguous_candidate_link'
    else:status='unlinked_no_local_provenance'
    return status,refs,verified_obs


def stratum(length):return 'short_lt15' if length<15 else 'length15_49' if length<50 else 'length_ge50'


def database_inventory(release,target_ids):
    """Read all tables/views and all columns; no identifier-like text is promoted automatically."""
    con=sqlite3.connect((release/'amylodb.sqlite').as_uri()+'?mode=ro&immutable=1',uri=True)
    con.row_factory=sqlite3.Row
    objects=[dict(x) for x in con.execute("SELECT name,type,sql FROM sqlite_master WHERE type IN ('table','view') ORDER BY type,name")]
    data={};inventory=[];mentions=[]
    for obj in objects:
        name=obj['name'];quoted='"'+name.replace('"','""')+'"'
        rows=[dict(x) for x in con.execute('SELECT * FROM '+quoted)]
        data[name]=rows
        info=[dict(x) for x in con.execute('PRAGMA table_info('+quoted+')')]
        colhits=collections.defaultdict(set);colrows=collections.Counter();nonempty=collections.Counter()
        for row in rows:
            for col,value in row.items():
                if value not in [None,'']:nonempty[col]+=1
                if not isinstance(value,str):continue
                hits=set(RECORD_TOKEN.findall(value)) & target_ids
                if hits:colhits[col].update(hits);colrows[col]+=1
        inventory.append({'object':name,'type':obj['type'],'rows':len(rows),'columns':info,'sql':obj['sql'],
            'nonempty_by_column':dict(sorted(nonempty.items())),
            'target_record_key_rows':sum(x.get('record_id') in target_ids for x in rows)})
        mentions.extend({'object':name,'column':col,'matching_rows':colrows[col],'distinct_target_ids':len(ids),
                         'interpretation':'exact_identifier_occurrence_only; not automatic provenance'} for col,ids in sorted(colhits.items()))
    con.close()
    return data,inventory,mentions


def file_inventory(release,target_ids):
    """Inspect every release artifact, including embedded HTML data, without executing scripts."""
    result=[]
    for file in sorted(release.iterdir()):
        if not file.is_file():continue
        item={'file':file.name,'sha256':sha(file),'rows':None,'fields':[],'target_id_rows':None,'scope':None}
        if file.suffix=='.tsv':
            rows=tsv(file);item.update(rows=len(rows),fields=list(rows[0]) if rows else [],
                target_id_rows=sum(any(str(x.get(k,'')) in target_ids for k in ['record_id','source','target','observation_id']) for x in rows),scope='all_columns_inspected; explicit keys required')
        elif file.name=='features.tsv.gz':
            import csv
            with gzip.open(file,'rt') as stream:rows=list(csv.DictReader(stream,delimiter='\t'))
            item.update(rows=len(rows),fields=list(rows[0]),target_id_rows=sum(x['record_id'] in target_ids for x in rows),scope='derived feature matrix; no source-key fields; no model evaluation')
        elif file.name=='AmyloDB.html':
            html=file.read_text();start=html.index('const db = ')+len('const db = ')
            db,_=json.JSONDecoder().raw_decode(html[start:]);target=[n for k,n in db['nodes'].items() if k in target_ids]
            item.update(rows=len(db['nodes']),fields=sorted({k for n in target for k in n}),target_id_rows=len(target),
                scope='embedded JSON parsed only; no JavaScript executed; target nonempty PMID count='+str(sum(any(n.get('pmids',[])) for n in target)))
            if any(any(n.get('pmids',[])) for n in target):raise ValueError('New HTML source fields require explicit review')
        elif file.name=='observations.fasta':
            headers=[x[1:] for x in file.read_text().splitlines() if x.startswith('>')]
            item.update(rows=len(headers),fields=['observation_id','chain_id','sequence'],target_id_rows=sum(x in target_ids for x in headers),scope='observation sequences; no record-to-observation join by sequence')
        elif file.suffix=='.json':
            data=read(file);item.update(fields=sorted(data) if isinstance(data,dict) else sorted(data[0]) if data else [],
                rows=len(data),scope='graph relationships or catalogue reconciliation/manifest; no source propagation from parent or sequence conflicts')
        elif file.name=='amylodb.sqlite':item['scope']='all tables and views inspected separately; readonly immutable connection'
        else:item['scope']='release documentation/checksum metadata; not row-specific experimental evidence'
        result.append(item)
    if len(result)!=21:raise ValueError('Release artifact census mismatch')
    return result


def build(project,out):
    project,out=Path(project),Path(out);frozen=verify(project)
    if out.resolve().is_relative_to((project/'data/reviews').resolve()) or out.resolve().is_relative_to((project.parent/'amylodb').resolve()):raise ValueError('Frozen package output forbidden')
    out.mkdir(parents=True,exist_ok=True)
    if any(out.iterdir()):raise ValueError('Output must be empty')
    release=project.parent/'amylodb/data/releases/amylodb-2026.12.03.graph1'
    policy=read(ROOT/'configs/stage011/provenance_policy.json')
    records=tsv(release/'records.tsv');assays=tsv(release/'assays.tsv')
    bykey={key(x):x for x in records}
    target_keys={key(x) for x in read(project/'data/reviews/010/results/record_screen.json') if x['status']==policy['target_stage010_status']}
    if len(target_keys)!=3040 or len(bykey)!=6533 or len(assays)!=218 or sum(x['experimental_label']=='non-amyloid' for x in records)!=3064:raise ValueError('Input population mismatch')
    target_ids={x[1] for x in target_keys}
    db,inventory,mentions=database_inventory(release,target_ids)
    snapshots={key(x):x for x in db['source_records_021']}
    if set(bykey)!=set(snapshots):raise ValueError('Catalogue snapshot key mismatch')
    for k,row in bykey.items():
        if row!={col:'' if value is None else str(value) for col,value in snapshots[k].items()}:raise ValueError('Catalogue snapshot field mismatch: '+str(k))
    screen={key(x):x for x in db['catalogue_screen_030']}
    if not target_keys <= set(screen):raise ValueError('Missing saved catalogue-screen keys')
    papers={x['pmid']:x for x in db['papers']}
    all_seq_counts=collections.Counter(x['sequence'] for x in records if x['sequence'])
    queue_seq_counts=collections.Counter(bykey[k]['sequence'] for k in target_keys)
    keyed=collections.defaultdict(list)
    for table in ['catalogue_screen_030','source_crosscheck_030','catalogue_review_030']:
        for row in db[table]:keyed[key(row)].append((table,row))
    structure_links=collections.defaultdict(list)
    for row in db['record_structure_links_030']:structure_links[key(row)].append(row)
    structures={x['pdb_id']:x for x in db['structures_030']}
    graph=read(release/'graph.json');graph_by_id={n['id']:n for n in graph['nodes']};parent_edges=collections.defaultdict(list)
    for e in graph['edges']:
        if e['source'] in target_ids:parent_edges[e['source']].append(e)
    rows=[];evidence=[];rejected=[];crosswalk=[];source_batches=collections.defaultdict(list)
    record_source_fields=['pmid','source_pmids','source_pmid','source_reference_raw','reference_raw']
    for k in sorted(target_keys):
        rec=bykey[k];cat=screen[k];rid=k[1];direct=[];obs=[]
        for table,row in [('records.tsv',rec),*keyed[k]]:
            for col in record_source_fields:
                value=row.get(col)
                if value:
                    direct.append({'source_db':k[0],'record_id':rid,'table':table,'field':col,'raw_value':value,
                        'basis':'explicit_record_source_field','parsed_identifiers':identifiers(value)})
        for a in assays:
            if a['record_id']==rid and a['source_db']==k[0]:
                obs.append({'observation_id':a['observation_id'],'basis':'explicit_record_observation_key'})
        # Other saved observation mappings have no hits in this population. Fail closed
        # if a new release adds a mapping that this frozen audit has not evaluated.
        for table in ['form_chains_022','regional_evidence_022','region_review_022','assay_structure_evidence_030']:
            if any(x.get('record_id')==rid and x.get('source_db')==k[0] for x in db[table]):
                raise ValueError('Unexpected additional observation mapping requires review: '+table+' '+rid)
        status,refs,observation_ids=resolve(direct,obs)
        evidence.extend(direct)
        reasons=[]
        if not observation_ids:reasons.append('no_explicit_record_observation_join')
        if not refs:
            reasons.append('no_explicit_publication_identifier')
            if cat.get('source_reference_raw')=='Switch Lab':reasons.append('source_field_names_lab_not_publication')
            elif not cat.get('source_reference_raw'):reasons.append('source_reference_field_empty')
        if len(refs)>1:reasons.append('multiple_cited_pmids_arm_attribution_unresolved')
        for link in structure_links[k]:
            rejected.append({'source_db':k[0],'record_id':rid,'kind':'sequence_only_structural_link',
                'target':link['pdb_id'],'candidate_pmids':structures.get(link['pdb_id'],{}).get('structural_pmid'),
                'stored_basis':link['link_basis'],'reason':'exact_one_letter_sequence does not identify source of the negative record',
                'used_for_provenance':False})
        if structure_links[k]:reasons.append('structural_hits_are_sequence_only_not_negative_assay_provenance')
        if cat.get('source_model'):
            rejected.append({'source_db':k[0],'record_id':rid,'kind':'model_filename','target':cat['source_model'],'candidate_pmids':None,
                'stored_basis':'source_model','reason':'filename is not an experimental PDB accession or a publication','used_for_provenance':False})
        links=[x for x in (cat.get('parent_link_records') or '').split('|') if x]
        for link_id in links:
            targets=[x for ck,x in screen.items() if ck[1]==link_id]
            crosswalk.append({'source_db':k[0],'record_id':rid,'linked_record_id':link_id,'stored_basis':cat['parent_link_basis'],
                'target_source_ids':sorted({ref for x in targets for field in ['source_pmid','source_reference_raw'] for ref in identifiers(x.get(field))}),
                'used_for_provenance':False,'reason':'saved parent mapping, not a row-specific assay/source citation'})
        if links:reasons.append('parent_crosswalk_not_experimental_provenance')
        for edge in parent_edges[rid]:
            if edge['kind'] not in ['belongs_to','co_mention','interaction']:raise ValueError('Unreviewed graph relation kind')
        gnode=graph_by_id[rid]
        if any(gnode.get(col) for col in ['pmid','source_pmids']):raise ValueError('New graph source fields require explicit evaluation')
        row={'source_db':k[0],'record_id':rid,'sequence':rec['sequence'],'sequence_length':len(rec['sequence']),
            'length_stratum':stratum(len(rec['sequence'])),'exact_sequence_count_queue':queue_seq_counts[rec['sequence']],
            'exact_sequence_count_release':all_seq_counts[rec['sequence']],
            'sequence_uniqueness_queue':'unique' if queue_seq_counts[rec['sequence']]==1 else 'repeated',
            'provenance_status':status,'source_identifiers':refs,'observation_ids':observation_ids,
            'source_reference_raw':cat.get('source_reference_raw'),'source_pmid':cat.get('source_pmid'),
            'publication_metadata_locally_available':[ref for ref in refs if ref.startswith('pmid:') and ref[5:] in papers],
            'catalogue_parent_accessions_context_only':cat.get('parent_accessions'),
            'parent_mapping_basis':cat.get('parent_link_basis'),'graph_context_edge_count':len(parent_edges[rid]),
            'reason_codes':sorted(reasons),'source_and_passport_review_ready':status=='resolved_source_or_assay_link',
            'primary_paper_verified':False,'assayed_material_verified':False,'negative_direct_endpoint_verified':False,
            'arm_window_verified':False,'group_independence_checked':False,'pilot_admissible':False}
        rows.append(row)
        if row['source_and_passport_review_ready']:
            for ref in refs:source_batches[ref].append(row)
    batches=[]
    for ref,rr in sorted(source_batches.items(),key=lambda x:(-len(x[1]),x[0])):
        paper=papers.get(ref[5:],{}) if ref.startswith('pmid:') else {}
        batches.append({'source_identifier':ref,'record_count':len(rr),'record_ids':[r['record_id'] for r in rr],
            'title_local':paper.get('title'),'doi_local':paper.get('doi'),
            'local_paper_metadata_status':'present' if paper else 'absent_not_an_access_verdict',
            'primary_access_status':'not_checked_in_local_provenance_stage',
            'required_review':['confirm source row and label meaning','defined assayed material and chemistry','direct negative morphology','same-arm observation window','conditions without imputation','joint graph with30 and both contours'],
            'independent_group_count':None})
    strata=[]
    for axis in ['source_db','length_stratum','sequence_uniqueness_queue']:
        counts=collections.Counter((r[axis],r['provenance_status']) for r in rows)
        strata.extend({'axis':axis,'value':value,'provenance_status':status,'records':n} for (value,status),n in sorted(counts.items()))
    summary={'stage':'011','records_release':6533,'negative_records':3064,'target_records':len(rows),
        'status_counts':dict(sorted(collections.Counter(r['provenance_status'] for r in rows).items())),
        'source_db_counts':dict(sorted(collections.Counter(r['source_db'] for r in rows).items())),
        'reason_counts':dict(sorted(collections.Counter(reason for r in rows for reason in r['reason_codes']).items())),
        'length_counts':dict(sorted(collections.Counter(r['length_stratum'] for r in rows).items())),
        'unique_sequence_strings_queue':len(queue_seq_counts),'records_with_repeated_sequence_queue':sum(r['exact_sequence_count_queue']>1 for r in rows),
        'source_review_records':sum(r['source_and_passport_review_ready'] for r in rows),'publication_batches':len(batches),
        'recovered_assay_links':sum(bool(r['observation_ids']) for r in rows),
        'structural_links_rejected':sum(x['kind']=='sequence_only_structural_link' for x in rejected),
        'structural_records_rejected':len({x['record_id'] for x in rejected if x['kind']=='sequence_only_structural_link'}),
        'model_filenames_not_used':sum(x['kind']=='model_filename' for x in rejected),
        'parent_crosswalks_not_used_for_source':len(crosswalk),
        'sqlite_tables':sum(x['type']=='table' for x in inventory),'sqlite_views':sum(x['type']=='view' for x in inventory),
        'cohort_n':30,'positive':25,'conditional_negative':5,'new_admissions':0,'training_ready':False,'model_fit_performed':False,
        'frozen_checks':frozen,'stage_scope':'local provenance recovery; no literature/assay admission or new independence certification'}
    emit(out,'provenance_records',rows);emit(out,'source_evidence',evidence)
    emit(out,'rejected_links',rejected);emit(out,'parent_crosswalk_context',crosswalk)
    emit(out,'source_review_queue',[r for r in rows if r['source_and_passport_review_ready']])
    emit(out,'publication_batches',batches);emit(out,'stratification',strata)
    emit(out,'sqlite_inventory',inventory);emit(out,'identifier_occurrences',mentions)
    emit(out,'release_file_inventory',file_inventory(release,target_ids))
    dump(out/'summary.json',summary)
    from report_011 import write_report
    write_report(out,summary,rows,batches)
    return summary


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--project',type=Path,default=ROOT);parser.add_argument('--out',type=Path,required=True)
    args=parser.parse_args();print(json.dumps(build(args.project,args.out),ensure_ascii=False))
