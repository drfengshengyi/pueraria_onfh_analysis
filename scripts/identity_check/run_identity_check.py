#!/usr/bin/env python3
"""Frozen marker audit and one internal-gate PPARG--P3 sensitivity; no refitting."""
from __future__ import annotations
import argparse, hashlib, json, platform, sys
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy import io, sparse, stats

ORIGINAL = {
    'arterial': ['EFNB2','SOX17','GJA4','GJA5','BMX','HEY1','SEMA3G'],
    'capillary': ['CA4','RGCC','EMCN','KDR','PLVAP','GPIHBP1','RAMP2'],
    'venous': ['ACKR1','NR2F2','EPHB4','SELP','VWF'],
    'lymphatic': ['PROX1','PDPN','LYVE1','CCL21','FLT4']}

def sha(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for block in iter(lambda:f.read(1048576),b''): h.update(block)
    return h.hexdigest()

def write_json(obj,path):
    def clean(x):
        if isinstance(x,dict): return {str(k):clean(v) for k,v in x.items()}
        if isinstance(x,(list,tuple)): return [clean(v) for v in x]
        if isinstance(x,np.generic): return clean(x.item())
        if isinstance(x,float) and not np.isfinite(x): return None
        return x
    Path(path).write_text(json.dumps(clean(obj),ensure_ascii=False,indent=2),encoding='utf-8')

def boolean(s): return s.fillna(False).astype(str).str.lower().isin(['true','1']).to_numpy()

def partial(a,b,cov):
    if len(a)<15:return np.nan
    cr=np.column_stack([stats.rankdata(cov[:,j]) for j in range(cov.shape[1])])
    cr=cr[:,np.std(cr,axis=0)>1e-10]
    if cr.shape[1]: cr=(cr-cr.mean(axis=0))/np.maximum(cr.std(axis=0),1e-8)
    design=np.column_stack([np.ones(len(a)),cr])
    def res(x):
        ranked=stats.rankdata(x)
        return ranked-design@np.linalg.lstsq(design,ranked,rcond=1e-8)[0]
    ar,br=res(a),res(b)
    if np.std(ar)<1e-10 or np.std(br)<1e-10:return np.nan
    return float(np.corrcoef(ar,br)[0,1])

def run(args):
    root=Path(args.project_root); out=Path(args.output_dir); out.mkdir(parents=True,exist_ok=True)
    protocol_path=Path(args.protocol); prot=json.loads(protocol_path.read_text(encoding='utf-8'))
    if args.input_dir and args.v7_results and args.v8_results:
        ip=Path(args.input_dir); r7=Path(args.v7_results); r8=Path(args.v8_results)
    elif any([args.input_dir,args.v7_results,args.v8_results]):
        raise ValueError('Supply all three explicit input/result directories together')
    else:
        v7=root/'execution_v7_feasibility'; v8=root/'execution_v8_application'
        ip=v7/'identity'; r7=v7/'cloud_snapshot_01/results/state_01'; r8=v8/'cloud_snapshot_01/results/state_01'
    paths={'counts':ip/'counts.mtx','genes':ip/'gene_metadata.tsv','metadata':ip/'cell_metadata.tsv',
           'usage':r7/'tables/lodo_heldout_cell_usage.tsv','lodo':r7/'tables/program_lodo_stability.tsv',
           'scores':r8/'tables/heldout_cell_continuous_identity_scores.tsv',
           'original_effect':r8/'tables/PPARG_ALDH2_HDAC6_by_donor.tsv',
           'original_manifest':r7/'input_manifest.json','protocol':protocol_path}
    for p in paths.values():
        if not p.is_file():raise FileNotFoundError(p)
        if out.resolve()==p.parent.resolve():raise ValueError('Output overlaps input directory')
    manifest=[{'input':k,'path':str(p),'bytes':p.stat().st_size,'sha256':sha(p)} for k,p in paths.items()]
    pd.DataFrame(manifest).to_csv(out/'input_manifest.tsv',sep='\t',index=False)
    original_hash={Path(x['path']).name:x['sha256'] for x in json.loads(paths['original_manifest'].read_text())}
    assert all(sha(paths[k])==original_hash[paths[k].name] for k in ['counts','genes','metadata'])
    md=pd.read_csv(paths['metadata'],sep='\t'); genes=pd.read_csv(paths['genes'],sep='\t').gene.astype(str).tolist()
    assert len(genes)==len(set(genes)) and not md.cell_id.duplicated().any()
    keep=boolean(md.analysis_keep)&md.donor_id.str.startswith('onfh').to_numpy()
    assert int(keep.sum())==2437
    main=md.loc[keep].reset_index(drop=True)
    scores=pd.read_csv(paths['scores'],sep='\t').set_index('cell_id')
    usage=pd.read_csv(paths['usage'],sep='\t').set_index('cell_id')
    assert scores.index.is_unique and usage.index.is_unique
    assert set(scores.index)==set(main.cell_id)==set(usage.index)
    scores=scores.loc[main.cell_id].reset_index(); usage=usage.loc[main.cell_id].reset_index()
    assert scores.donor_id.equals(main.donor_id) and usage.donor_id.equals(main.donor_id)
    raw=sparse.csr_matrix(io.mmread(paths['counts']).T)
    assert raw.shape==(len(md),len(genes)) and np.all(raw.data>=0) and np.all(raw.data==np.round(raw.data))
    total=np.asarray(raw.sum(axis=1)).ravel(); assert np.allclose(total,md.n_count)
    query=sorted(set(sum(prot['groups'].values(),[])+['PPARG']))
    assert all(g in genes for g in query), 'Marker absent: do not fill missing genes with zero'
    idx={g:i for i,g in enumerate(genes)}
    counts=raw[keep][:,[idx[g] for g in query]].toarray()
    # Match frozen v8 multiplication order so floating-point rank ties reproduce.
    norm=np.log1p(counts*(10000/total[keep,None])); det=counts>0
    qi={g:i for i,g in enumerate(query)}
    labels=scores.heldout_heuristic_subtype.astype(str).to_numpy(); donors=main.donor_id.to_numpy()
    core=det[:,[qi[g] for g in prot['groups']['arterial_core3']]].sum(axis=1)
    strict=(labels=='arterial')&(core>=2)
    markerdef=[]
    for group,members in prot['groups'].items():
        for g in members:
            original_groups=[s for s,panel in ORIGINAL.items() if g in panel]
            markerdef.append({'audit_group':group,'gene':g,'source':'original_v7' if group.endswith('original') else ('2022' if group.endswith('2022') else '2026'),
                              'original_identity_panels':'|'.join(original_groups),'used_in_original_identity':bool(original_groups),
                              'role':'within-rule check' if original_groups else 'complementary marker, not an independent identity label'})
    pd.DataFrame(markerdef).to_csv(out/'marker_definitions.tsv',sep='\t',index=False)
    summary=[]; panels=[]; counts_rows=[]
    scopes=['all','arterial','capillary','venous','lymphatic','unresolved','arterial_core2']
    for d in sorted(set(donors)):
        for scope in scopes:
            m=(donors==d)&(True if scope=='all' else strict if scope=='arterial_core2' else labels==scope)
            n=int(m.sum()); counts_rows.append({'donor_id':d,'scope':scope,'cells':n})
            for g in query:
                j=qi[g]; nd=int(det[m,j].sum())
                summary.append({'donor_id':d,'scope':scope,'gene':g,'cells':n,'detected_cells':nd,
                                'detection_fraction':nd/n if n else np.nan,'mean_log1p_cp10k':float(norm[m,j].mean()) if n else np.nan})
            for group,members in prot['groups'].items():
                js=[qi[g] for g in members]; dd=det[m][:,js].sum(axis=1)
                panels.append({'donor_id':d,'scope':scope,'marker_group':group,'cells':n,'genes_in_group':len(js),
                               'cells_any_detected':int((dd>=1).sum()),'cells_at_least_two_detected':int((dd>=2).sum()),
                               'mean_markers_detected':float(dd.mean()) if n else np.nan,
                               'mean_log1p_cp10k_panel':float(norm[m][:,js].mean()) if n else np.nan})
    for name,rows in [('donor_scope_counts',counts_rows),('donor_scope_marker_summary',summary),('donor_scope_panel_summary',panels)]:
        pd.DataFrame(rows).to_csv(out/(name+'.tsv'),sep='\t',index=False,na_rep='NA')
    cells=main[['cell_id','donor_id','author_endothelial']].copy(); cells['heldout_heuristic_subtype']=labels
    cells['arterial_core3_detected']=core; cells['arterial_core2_sensitivity']=strict
    for g in query: cells[g+'_count']=counts[:,qi[g]]; cells[g+'_log1p_cp10k']=norm[:,qi[g]]
    cells.to_csv(out/'cell_marker_audit.tsv',sep='\t',index=False)
    cross=cells.groupby(['donor_id','heldout_heuristic_subtype','author_endothelial'],dropna=False).size().rename('cells').reset_index()
    cross.to_csv(out/'author_endothelial_boolean_crosswalk.tsv',sep='\t',index=False)
    cos=pd.read_csv(paths['lodo'],sep='\t'); cosine=cos[cos.program=='P3'].set_index('donor_id').loading_cosine_original_expression_scale.to_dict()
    cov=scores[prot['covariates']].to_numpy(); expr=norm[:,qi['PPARG']]; ppdet=det[:,qi['PPARG']]; p3=usage.P3.to_numpy()
    assoc=[]
    for d in sorted(set(donors)):
        for scope in ['arterial','arterial_core2']:
            m=(donors==d)&((labels=='arterial') if scope=='arterial' else strict)
            n=int(m.sum()); nd=int(ppdet[m].sum()); frac=nd/n if n else np.nan
            reasons=[]
            if n<20:reasons.append('fewer_than_20_cells')
            if nd<5:reasons.append('fewer_than_5_PPARG_detected')
            if not n or frac<.1:reasons.append('PPARG_detection_below_0.10')
            if cosine[d]<.5:reasons.append('P3_lodo_cosine_below_0.5')
            rho=partial(expr[m],p3[m],cov[m]) if not reasons else np.nan
            if not reasons and not np.isfinite(rho):reasons.append('nonfinite_adjusted_rho')
            assoc.append({'donor_id':d,'scope':scope,'cells':n,'PPARG_detected_cells':nd,'PPARG_detection_fraction':frac,
                          'P3_lodo_cosine':cosine[d],'adjusted_spearman':rho,'evaluable':not reasons,
                          'reason':'eligible' if not reasons else '|'.join(reasons)})
    a=pd.DataFrame(assoc);a.to_csv(out/'PPARG_P3_donor_sensitivity.tsv',sep='\t',index=False,na_rep='NA')
    original=pd.read_csv(paths['original_effect'],sep='\t')
    original=original[(original.target=='PPARG')&(original.state=='P3')&(original.scope=='arterial')].set_index('donor_id')
    audit=[]
    for row in a[a.scope=='arterial'].to_dict('records'):
        old=original.loc[row['donor_id']]; oldok=boolean(pd.Series([old.evaluable_v8]))[0]
        ok=row['evaluable']==oldok and (not oldok or abs(row['adjusted_spearman']-old.adjusted_spearman_v8)<1e-9)
        audit.append({'donor_id':row['donor_id'],'original_v8_rho':old.adjusted_spearman_v8,'reproduced_rho':row['adjusted_spearman'],'matches':ok})
    pd.DataFrame(audit).to_csv(out/'original_v8_effect_reproduction.tsv',sep='\t',index=False,na_rep='NA')
    common=set(a[(a.scope=='arterial')&a.evaluable].donor_id)&set(a[(a.scope=='arterial_core2')&a.evaluable].donor_id)
    aggregate=[]
    for scope in ['arterial','arterial_core2']:
        for ds in ['available','common']:
            sub=a[(a.scope==scope)&a.evaluable]
            if ds=='common':sub=sub[sub.donor_id.isin(common)]
            rho=sub.adjusted_spearman
            aggregate.append({'scope':scope,'donor_set':ds,'donors_evaluable':len(sub),'donor_ids':'|'.join(sub.donor_id),
                              'median_adjusted_spearman':float(rho.median()) if len(sub) else np.nan,
                              'donors_positive':int((rho>0).sum()),'donors_negative':int((rho<0).sum())})
    pd.DataFrame(aggregate).to_csv(out/'PPARG_P3_sensitivity_summary.tsv',sep='\t',index=False,na_rep='NA')
    validation={'main_cells':len(main),'donor_cells':main.groupby('donor_id').size().to_dict(),
                'marker_count':len(query),'all_requested_markers_present':True,'counts_hash_matches_v7':True,
                'matrix_total_counts_match_metadata':True,'cell_join_one_to_one':True,'all_original_v8_effects_reproduced':all(x['matches'] for x in audit),
                'strict_subset_cells':int(strict.sum()),'strict_subset_within_original_arterial':bool(np.all(labels[strict]=='arterial')),
                'original_detailed_subtype_labels_in_supplied_inputs':False,'original_author_label_available':'author_endothelial boolean only',
                'protocol_sha256':sha(protocol_path),'script_sha256':sha(Path(__file__)),
                'python':sys.version,'platform':platform.platform(),'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,
                'no_program_refit':True,'no_new_identity_labels':True,'independent_anatomical_validation':False}
    assert validation['all_original_v8_effects_reproduced'], 'Original v8 reproduction failed'
    write_json(validation,out/'validation.json')
    print(json.dumps(validation,ensure_ascii=False,indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--project-root',required=True)
    p.add_argument('--input-dir');p.add_argument('--v7-results');p.add_argument('--v8-results')
    p.add_argument('--output-dir',required=True);p.add_argument('--protocol',default=str(Path(__file__).with_name('protocol.json')))
    run(p.parse_args())
