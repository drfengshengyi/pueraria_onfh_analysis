from pathlib import Path
import csv,json,hashlib
ROOT=Path(__file__).resolve().parents[2]
OUT=Path(__file__).resolve().parent
OLD=ROOT/'execution_v4_evidence'/'chembl_reaudit'/'enriched'
def read(name):
    with (OLD/name).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
allrows=read('activity_evidence.csv')
strict=read('metadata_screened_source_review_queue.csv')
strictgenes={g for r in strict for g in r['gene_symbols'].split('|') if g}
mappedgenes={g for r in allrows for g in r.get('gene_symbols','').split('|') if g}
extension={'PPARA','PPARG'}
rows=[]
for g in sorted(mappedgenes|extension):
    records=[r for r in allrows if g in r.get('gene_symbols','').split('|')]
    rows.append({'gene':g,'candidate_layer':'human_primary_endpoint_review' if g in strictgenes else 'prespecified_literature_extension' if g in extension else 'mapped_activity_audit','compounds':'|'.join(sorted({r['compound_name'] for r in records})) if records else 'Daidzein','record_count':len(records),'activity_ids':'|'.join(r['activity_id'] for r in records),'source':'PMID38477605;10.4149/gpb_2023041' if g in extension else 'v4_frozen_activity_evidence','direction_status':'activation_reported_primary_article_pending_fulltext_audit' if g in extension else 'retain_positive_censored_conflicting_and_unknown_separately','selection_basis':'source_evidence_before_any_v7_state_result','not_all_records_are_positive':True})
with (OUT/'frozen_candidate_genes.tsv').open('w',encoding='utf-8',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0],delimiter='\t');w.writeheader();w.writerows(rows)
with (OUT/'frozen_core_pharmacology_records.tsv').open('w',encoding='utf-8',newline='') as f:
    w=csv.DictWriter(f,fieldnames=strict[0],delimiter='\t');w.writeheader();w.writerows(strict)
manifest={'date':'2026-10-28','status':'FROZEN_BEFORE_V7_STATE_RESULTS','core_compounds':['Puerarin','Daidzin','Daidzein'],'source_records_total':len(allrows),'human_primary_endpoint_review_records':len(strict),'human_primary_endpoint_review_genes':sorted(strictgenes),'mapped_activity_genes':sorted(mappedgenes),'literature_extension_genes':sorted(extension),'all_model_exclusion_genes':sorted(mappedgenes|extension),'core_scope_rule':'All 21 pre-existing metadata-screened human primary endpoint records, including censored and source-unresolved records; no selecting by ONFH state','broad_scope_rule':'All explicitly gene-mapped activity records from v4; uncertain species, function and weak measurements retained as audit layer, not established drug targets','extension_rule':'Daidzein PPARA and PPARG primary experimental evidence PMID38477605 found before v7 state output; extension evaluated separately from original 21-record core','unmapped_records':sum(not r.get('gene_symbols') for r in allrows),'unmapped_policy':'Retained in original 573-record inventory; no name-inferred gene mapping or missing-as-negative conversion','input_hashes':{str(OLD/n):sha(OLD/n) for n in ['activity_evidence.csv','metadata_screened_source_review_queue.csv']}}
(OUT/'candidate_freeze_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'genes':manifest['all_model_exclusion_genes'],'n_genes':len(rows),'core_genes':sorted(strictgenes),'file':str(OUT/'frozen_candidate_genes.tsv')},ensure_ascii=False))
