"""Prepare published compound response tables without inventing sample identities.

Run with Codex bundled Python (openpyxl). All transformations are audited.
"""
from pathlib import Path
import csv, gzip, hashlib, json, math, re
from collections import Counter, defaultdict
import openpyxl

BASE = Path(__file__).resolve().parent
RAW = BASE / 'source_cache'
OUT = BASE / 'processed'
OUT.mkdir(exist_ok=True)

def dump_tsv(path, rows, fields):
    op = gzip.open if str(path).endswith('.gz') else open
    with op(path, 'wt', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter='\t', extrasaction='ignore')
        w.writeheader(); w.writerows(rows)

def geo_samples(path):
    result, record = {}, None
    for line in path.read_text(encoding='utf-8').splitlines():
        if line.startswith('^SAMPLE = '):
            key = line.split(' = ', 1)[1]; record = defaultdict(list); result[key] = record
        elif line.startswith('^'):
            record = None
        elif record is not None and line.startswith('!Sample_') and ' = ' in line:
            k,v = line.split(' = ',1); record[k.removeprefix('!Sample_')].append(v)
    return result

allgenes, compounds, audits, raw_out = set(), {}, {}, []
for compound in ['Daidzein','Daidzin']:
    path = RAW / f'GSE226627_{compound}.xlsx'
    rows = list(openpyxl.load_workbook(path, read_only=True, data_only=True).active.values)
    grouped = defaultdict(list); errors = Counter(); invalid_ids = []
    for row_number,(gene,value) in enumerate(rows[1:], 2):
        raw_gene = gene
        symbol_verified_format = isinstance(gene,str) and bool(re.fullmatch(r'[A-Za-z][A-Za-z0-9_.-]*',gene.strip()))
        gene = str(gene).strip() if gene is not None else ''
        finite = isinstance(value,(int,float)) and math.isfinite(value)
        errors[str(value) if not finite else 'finite'] += 1
        raw_out.append({'compound':compound,'excel_row':row_number,'gene':gene,'gene_id_status':'symbol_form' if symbol_verified_format else 'ambiguous_non_symbol_identifier','raw_value':value,'numeric_log2ratio':value if finite else '', 'value_status':'finite' if finite else 'unavailable_in_published_table'})
        if not symbol_verified_format:
            invalid_ids.append({'excel_row':row_number,'raw_identifier':str(raw_gene),'raw_value':value,'reason':'Non-symbol numeric or malformed identifier; possible spreadsheet conversion; excluded from symbol matrix without guessing repair.'})
        if symbol_verified_format:
            grouped[gene].append(float(value) if finite else None)
    # Preserve one unique symbol. Identical finite duplicate values can be retained;
    # conflicting duplicates are made NA, never selected by desired direction.
    clean, duplicates = {}, []
    for gene, values in grouped.items():
        valid = sorted(set(x for x in values if x is not None))
        clean[gene] = valid[0] if len(valid)==1 else None
        if len(values)>1:
            duplicates.append({'gene':gene,'source_values':values,'retained_value':clean[gene], 'policy':'same_finite_value_or_single_available_value_retained; conflicting_finite_values_NA'})
    compounds[compound] = clean; allgenes |= set(clean)
    audits[compound] = {'source_file':str(path),'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'rows_published':len(rows)-1,'unique_nonempty_symbols':len(clean),'finite_values_after_unique_mapping':sum(v is not None for v in clean.values()),'raw_value_counts':dict(errors),'duplicate_symbols':duplicates,'excluded_ambiguous_identifiers':invalid_ids,'excluded_ambiguous_identifier_rows':len(invalid_ids)}

matrix = [{'gene':g, **{c:compounds[c].get(g) if compounds[c].get(g) is not None else '' for c in compounds}} for g in sorted(allgenes)]
dump_tsv(OUT/'GSE226627_gene_log2response.tsv.gz',matrix,['gene','Daidzein','Daidzin'])
dump_tsv(OUT/'GSE226627_published_value_audit.tsv.gz',raw_out,['compound','excel_row','gene','gene_id_status','raw_value','numeric_log2ratio','value_status'])
meta = []
for c,gsms in [('Daidzein','GSM7080530|GSM7080531'),('Daidzin','GSM7080528|GSM7080529')]:
    meta.append({'matrix_column':c,'compound':c,'cell_type':'MCF-7 human breast cancer cell line','dose_uM':10,'duration_h':72,'control':'0.1% DMSO','treatment_GSM':gsms,'control_GSM':'GSM7080510|GSM7080511|GSM7080512','treatment_library_count':2,'control_library_count':3,'value':'published log2(compound FPKM / control FPKM)','replicate_level_matrix':False,'aggregation_detail':'Cuffdiff FPKM per GEO; exact aggregation formula not stated','filtering_rule':'No explicit post-filter stated in GEO; all 26237 published rows retained in raw audit; Excel #DIV/0!/#NUM! remain NA; 28 numeric identifiers excluded without guessed repair; conflicting duplicate symbols NA','analysis_role':'descriptive cross-cell-type compound response only; no replicate inference; score actual finite intersection and report coverage','bone_endothelial':False,'alcohol_exposure':False,'source_url':'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE226627'})
dump_tsv(OUT/'GSE226627_response_metadata.tsv',meta,list(meta[0]))

manifest = []
for series,prj,selected in [('GSE277758','PRJNA1163890',{'GSM8528959','GSM8528960','GSM8528961','GSM8528998','GSM8528999','GSM8529000'}),('GSE226627','PRJNA940837',{'GSM7080510','GSM7080511','GSM7080512','GSM7080528','GSM7080529','GSM7080530','GSM7080531'})]:
    samples=geo_samples(RAW/f'{series}_family.txt')
    with open(RAW/f'{prj}_runs.tsv', encoding='utf-8') as f:
        for row in csv.DictReader(f, delimiter='\t'):
            matches = set(re.findall(r'GSM\d+',row['experiment_title']+' '+row['library_name'])) & selected
            if len(matches)!=1: continue
            gsm=matches.pop(); s=samples[gsm]
            m={'series':series,'GSM':gsm,**row,'title':'|'.join(s['title']),'treatment_protocol':'|'.join(s['treatment_protocol_ch1']), 'group': 'DMSO' if ('DMSO' in s['title'][0] or 'Ctrl' in s['title'][0]) else ('Daidzin' if 'Daidzin' in s['title'][0] else 'Daidzein'), 'compressed_fastq_bytes':sum(int(x) for x in row['fastq_bytes'].split(';')),'raw_fastq_downloaded':False,'processed_column_mapping_status':'a/b/c-to-set1/2/3 not explicitly documented; group identity known' if series=='GSE277758' else 'published group-level log2 ratios; no replicate columns'}
            manifest.append(m)
dump_tsv(OUT/'compound_raw_read_manifest.tsv',manifest,list(manifest[0]))

# Preserve GSE277758 filtered TPMs separately, with original column labels. The
# ambiguity is explicit: there is no fabricated GSM/sample pairing or DE matrix.
daid = list(csv.DictReader(gzip.open(RAW/'GSE277758_Daidzein_Processed.txt.gz','rt',encoding='utf-8'), delimiter='\t'))
dmso_w = list(openpyxl.load_workbook(RAW/'GSE277758_DMSO_Processed.xlsx',read_only=True,data_only=True).active.values)
dmso = [dict(zip(dmso_w[0],r)) for r in dmso_w[1:]]
for c, rows in [('Daidzein',daid),('DMSO',dmso)]:
    dump_tsv(OUT/f'GSE277758_{c}_published_filtered_TPM.tsv.gz',rows,list(rows[0]))
gene_sets = [{str(r['Gene Symbol']).strip("' ") for r in rows} for rows in (daid,dmso)]
audit={'GSE226627':{'orientation':'positive = higher expression under compound vs control; source explicitly states log2(compound/control)','unit':'published group aggregate log2 FPKM ratio; not sample-level counts','mapping':'published gene symbol; no alias conversion; duplicates handled without direction selection','missing_policy':'unavailable or conflicting duplicate values retained as NA, never zero','compounds':audits,'rows_output':len(matrix),'both_compounds_finite':sum(r['Daidzein']!='' and r['Daidzin']!='' for r in matrix),'inferential_limit':'No biological replicate variance or inferential p values can be calculated from these published aggregate columns.'},'GSE277758':{'source_files':['GSE277758_Daidzein_Processed.txt.gz','GSE277758_DMSO_Processed.xlsx'],'published_rows':{'Daidzein':len(daid),'DMSO':len(dmso)},'shared_symbols':len(gene_sets[0]&gene_sets[1]),'individual_GSM_to_TPM_columns':'unresolved: DMSO_a/b/c versus GEO set1/2/3 not explicitly mapped','group_identity':'verified from compound-specific table and GEO treatment groups','suitability':'filtered group tables are not an unbiased whole-transcriptome/DE background; preserve only as source material pending raw quantification','raw_manifest_total_bytes':sum(r['compressed_fastq_bytes'] for r in manifest if r['series']=='GSE277758'),'raw_reprocessing_next_step':'download six paired-end runs from manifest, quantify all samples against one frozen human transcriptome and compare unpaired groups; do not pair by suffix'},'source_provenance':'source_cache/*.provenance.json','no_state_results_used':True}
(OUT/'compound_matrix_processing_audit.json').write_text(json.dumps(audit,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'matrix':str(OUT/'GSE226627_gene_log2response.tsv.gz'),'rows':len(matrix),'finite':{c:audits[c]['finite_values_after_unique_mapping'] for c in audits},'GSE277758':audit['GSE277758']},ensure_ascii=False,indent=2))
