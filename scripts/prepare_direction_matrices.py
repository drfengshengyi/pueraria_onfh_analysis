"""Audit public matrices without using v7 ONFH state outputs."""
from pathlib import Path
import csv,gzip,json,hashlib,io,re
import pandas as pd
import numpy as np
BASE=Path(__file__).resolve().parent;SRC=BASE/'source_cache';OUT=BASE/'processed';OUT.mkdir(exist_ok=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def matrix_meta(path):
    meta={};table=[];inside=False
    with gzip.open(path,'rt',encoding='utf-8') as f:
        for line in f:
            if line.startswith('!series_matrix_table_begin'):inside=True;continue
            if line.startswith('!series_matrix_table_end'):break
            if inside:table.append(line)
            elif line.startswith('!Sample_'):
                row=next(csv.reader([line],delimiter='\t'));meta.setdefault(row[0],[]).append(row[1:])
    df=pd.read_csv(io.StringIO(''.join(table)),sep='\t',index_col=0) if len(table)>1 else None
    return meta,df
def writematrix(df,path):
    df.index.name='gene';df.to_csv(path,sep='\t',compression='gzip')
def value(meta,key,i):return meta[key][0][i]
audit={'date':'2026-10-28','status':'PROCESSED_NUMERIC_MATRICES_READY','input_sha256':{},'source_roles':'Independent of SRP361778 ONFH discovery; GSE206927 reserved external perturbation characterization, not unbiased multi-target ranking benchmark; GSE60332 independent bone endothelial injury background.'}

ppath=SRC/'GSE206927_hVEC_siPPARG_raw_TPM_matrix.txt.gz'
raw=pd.read_csv(ppath,sep='\t',index_col=0)
assert raw.shape[1]==12 and raw.index.notna().all()
assert np.isfinite(raw.to_numpy()).all() and (raw.to_numpy()>=0).all()
pp=raw.groupby(level=0,sort=True).median()
assert pp.index.is_unique
meta,_=matrix_meta(SRC/'GSE206927_series_matrix.txt.gz')
assert list(raw.columns)==meta['!Sample_title'][0]
samples=[]
for i,s in enumerate(raw.columns):
    samples.append({'sample':s,'gsm':value(meta,'!Sample_geo_accession',i),'condition':s.rsplit('_',1)[0],'pparg_knockdown':int('PPARG KD' in s),'oxldl':int(s.startswith('OxLDL')),'reported_replicate_suffix':s.rsplit('_',1)[1],'donor_id':'UNKNOWN_NOT_INFERRED_FROM_SUFFIX','paired_block':'','species':'Homo sapiens','cell_type':'primary human aortic valvular endothelial cells','sex':'male','perturbation':'PPARG siRNA 750 nM; 48 h after transfection oxLDL 150 ug/mL or no oxLDL for 24 h','matrix_units':'TPM','inference_scope':'replicate-level descriptive; biological donor identity not established'})
pd.DataFrame(samples).to_csv(OUT/'GSE206927_samples.tsv',sep='\t',index=False)
writematrix(pp,OUT/'GSE206927_gene_tpm.tsv.gz')
groups={x['condition']:[s['sample'] for s in samples if s['condition']==x['condition']] for x in samples}
pparg_means={k:float(pp.loc['PPARG',v].mean()) for k,v in groups.items()}
audit['GSE206927']={'n_input_rows':len(raw),'n_unique_gene_symbols':len(pp),'n_samples':len(samples),'group_sizes':{k:len(v) for k,v in groups.items()},'mapping':'gene symbols supplied by source; no external remapping','duplicate_symbol_rows':int(raw.index.duplicated().sum()),'duplicate_collapse':'median across rows for identical symbols, not selected by effect','units':'TPM, not raw counts; do not supply to DESeq2 as counts','filter':'No expression or effect-direction filtering; all finite nonnegative source genes retained','donor_identity':'Unreported in retrieved GEO and original methods; 3 samples per group must not be called 3 donors','pairing':'No donor blocks assigned; replicate suffix does not establish pairing','PPARG_TPM_group_means':pparg_means,'PPARG_KD_to_NC_ratios':{'NT':pparg_means['NT-PPARG KD']/pparg_means['NT-NC'],'OxLDL':pparg_means['OxLDL-PPARG KD']/pparg_means['OxLDL-NC']},'contrasts':['NT-PPARG KD minus NT-NC on log2(TPM+1)','OxLDL-PPARG KD minus OxLDL-NC on log2(TPM+1)','interaction: second minus first']}

gmeta,probe=matrix_meta(SRC/'GSE60332_series_matrix.txt.gz')
assert probe.shape[1]==8
assert np.isfinite(probe.to_numpy()).all()
annlines=[];started=False
with gzip.open(SRC/'GPL19072_052909_D_GEO_20130704.txt.gz','rt',encoding='utf-8') as f:
    for line in f:
        if line.startswith('ID\tCOL\tROW\tNAME\t'):started=True
        if started:
            if line.startswith('!platform_table_end'):break
            annlines.append(line)
ann=pd.read_csv(io.StringIO(''.join(annlines)),sep='\t',dtype=str,keep_default_na=False)
def symbols(s):return {t.strip() for t in re.split(r'\s*///\s*|\s*;\s*|\s*\|\s*|\s*,\s*',s) if t.strip()}
references={}
for platform in ['GPL14550','GPL16699']:
    lines=[];started=False
    with (SRC/(platform+'_full.txt')).open(encoding='utf-8') as f:
        for line in f:
            if line.startswith('!platform_table_begin'):started=True;continue
            if line.startswith('!platform_table_end'):break
            if started:lines.append(line)
    ref=pd.read_csv(io.StringIO(''.join(lines)),sep='\t',dtype=str,keep_default_na=False)
    idcol='NAME' if 'NAME' in ref else 'ID'
    for item in ref[[idcol,'SEQUENCE','GENE_SYMBOL','CONTROL_TYPE']].itertuples(index=False,name=None):
        name,seq,syms,control=item
        if control not in ['', 'FALSE','false','0'] or not seq.strip() or not syms.strip():continue
        key=(name,seq.strip().upper());entry=references.setdefault(key,{'symbols':set(),'platforms':set()})
        entry['symbols'].update(symbols(syms));entry['platforms'].add(platform)
combined={}
for name,seq,syms,control in ann[['NAME','SEQUENCE','GENE_SYMBOL','CONTROL_TYPE']].itertuples(index=False,name=None):
    item=combined.setdefault(name,{'symbols':set(),'platforms':set(),'control':False,'n':0,'seqs':set()})
    item['n']+=1;item['control']|=control not in ['', 'FALSE','false','0'];item['seqs'].add(seq.strip().upper())
    if syms.strip():item['symbols'].update(symbols(syms));item['platforms'].add('GPL19072')
    ref=references.get((name,seq.strip().upper()))
    if ref:item['symbols'].update(ref['symbols']);item['platforms'].update(ref['platforms'])
maps={};maprows=[]
for name,item in combined.items():
    tokens=item['symbols'];status='control_excluded' if item['control'] else 'sequence_ambiguity_excluded' if len(item['seqs'])!=1 else 'unique_symbol' if len(tokens)==1 else 'unmapped' if not tokens else 'ambiguous_symbol_excluded'
    gene=next(iter(tokens)) if status=='unique_symbol' else ''
    if gene:maps[name]=gene
    maprows.append({'probe':name,'gene':gene,'mapping_status':status,'annotated_symbols':'|'.join(sorted(tokens)),'n_annotation_rows':item['n'],'mapping_platforms':'|'.join(sorted(item['platforms'])),'sequence_verification':'exact_probe_name_AND_full_sequence; not name-only mapping'})
mapdf=pd.DataFrame(maprows);mapdf.to_csv(OUT/'GSE60332_probe_gene_map.tsv.gz',sep='\t',index=False,compression='gzip')
probe.index=probe.index.astype(str)
mapped=probe.loc[probe.index.isin(maps)].copy()
mapped.index=mapped.index.map(maps)
genes=mapped.groupby(level=0,sort=True).median()
assert genes.index.is_unique and len(genes)>5000
writematrix(genes,OUT/'GSE60332_gene_log2ratio.tsv.gz')
gsamples=[]
for i,gsm in enumerate(probe.columns):
    chars={x[i].split(': ',1)[0]:x[i].split(': ',1)[1] for x in gmeta['!Sample_characteristics_ch1'] if ': ' in x[i]}
    gsamples.append({'sample':gsm,'gsm':gsm,'donor_id':gsm,'paired_block':gsm,'array_title':value(gmeta,'!Sample_title',i),'age':chars.get('age',''),'sex':chars.get('gender',''),'species':'Homo sapiens','cell_type':'cultured femoral head bone microcirculatory endothelial cell','clinical_source':'femoral neck fracture','treatment':'hydrocortisone 0.1 mg/mL 24 h','reference':'same donor untreated culture','matrix_units':'75th percentile normalized log2 treated/untreated','orientation':'positive = higher after hydrocortisone','independence_unit':'8 source subjects; one paired contrast per array'})
pd.DataFrame(gsamples).to_csv(OUT/'GSE60332_samples.tsv',sep='\t',index=False)
audit['GSE60332']={'n_input_probe_rows':len(probe),'n_samples':8,'n_unique_input_probes':int(probe.index.nunique()),'n_annotation_rows':len(ann),'annotation_control_values':ann['CONTROL_TYPE'].value_counts().to_dict(),'probe_mapping_counts':mapdf['mapping_status'].value_counts().to_dict(),'n_mapped_matrix_probe_rows':len(mapped),'n_unique_gene_symbols':len(genes),'mapping':'GPL19072 official full design has empty GENE_SYMBOL. Exact probe name AND full sequence matched to official GPL14550/GPL16699 annotation; conflicting gene mappings excluded. No sequence-only or name-only inference.','gene_collapse':'Within each donor, median of all probes with one unambiguous official gene symbol; no selecting by statistical significance or response direction','filter':'Control probes, empty, sequence-ambiguous and multi-symbol mappings excluded; no response filtering; retain all finite source values','units':'75th percentile normalized log2 ratio treated/untreated from GEO GSM VALUE description; not counts; not 16 independent expression samples','orientation':'positive = hydrocortisone treated greater than same donor untreated','orientation_source':'GSM1471888.txt #VALUE description; channels also audited','treatment':'0.1 mg/mL hydrocortisone for 24 h','donors':8,'source_scope':'human bone endothelial stress background, not alcohol challenge or compound treatment'}

for n in ['GSE206927_hVEC_siPPARG_raw_TPM_matrix.txt.gz','GSE206927_series_matrix.txt.gz','GSE60332_series_matrix.txt.gz','GPL19072_052909_D_GEO_20130704.txt.gz','GPL14550_full.txt','GPL16699_full.txt','GSM1471888.txt']:audit['input_sha256'][n]=sha(SRC/n)
audit['output_sha256']={p.name:sha(p) for p in OUT.iterdir() if p.is_file()}
(OUT/'processing_audit.json').write_text(json.dumps(audit,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(audit,ensure_ascii=False,indent=2))
