"""Compile the frozen 3-compound x 32-target evidence inventory and clinical audit.
This script does not calculate a target score or modify frozen response matrices.
"""
from pathlib import Path
import hashlib, json, re, xml.etree.ElementTree as ET
import pandas as pd
import numpy as np

B=Path(__file__).resolve().parent
P=B.parents[1]
V7=P/'execution_v7_feasibility/evidence'
SOURCE=P/'execution_v4_evidence/chembl_reaudit/enriched/activity_evidence.csv'
def save(df,name): df.to_csv(B/name,sep='\t',index=False,na_rep='')
def join(s): return '|'.join(sorted({str(x) for x in s if str(x) and str(x)!='nan'}))
def digest(p): return hashlib.sha256(p.read_bytes()).hexdigest()

activity=pd.read_csv(SOURCE,dtype=str).fillna('')
genes=pd.read_csv(V7/'frozen_candidate_genes.tsv',sep='\t',dtype=str).fillna('')
core=pd.read_csv(V7/'frozen_core_pharmacology_records.tsv',sep='\t',dtype=str).fillna('')
direction=pd.read_csv(V7/'direction_evidence.tsv',sep='\t',dtype=str).fillna('')
response=pd.read_csv(B/'processed/GSE226627_gene_log2response.tsv.gz',sep='\t').set_index('gene')

extra=[
 dict(evidence_id='E17',compound='Daidzein',target_or_mediator='ESR1|ESR2|PPARA|PPARG',action='concurrent receptor transactivation; dose- and receptor-balance dependent',experimental_context='mouse marrow stromal cells and mouse KS483 osteoprogenitor cells',functional_endpoint='ALP, nodules, adipocytes and receptor reporter',direction_within_context='low-dose osteogenic support; higher-dose adipogenesis; PPARgamma activation inhibits osteogenesis',dose_duration='daidzein <20 uM supported osteogenesis; >30 uM inhibited osteogenesis and increased adipogenesis; ICI182780 changes dose response; exact duration not verified from abstract',original_study_id='PMID15068509;10.1359/jbmr.040120',source_url='https://pubmed.ncbi.nlm.nih.gov/15068509/',evidence_level='primary_abstract_verified',analysis_role='cross_cell_type_direction_constraint; prior receptor evidence',overlap_with_SRP361778='NO_DIFFERENT_STUDY',source_previously_seen='new_v8_source',limitations='Does not demonstrate harmful effect in bone endothelial cells. Cannot infer whole-bone protection from endothelial PPARgamma activation.'),
 dict(evidence_id='E18',compound='Puerarin',target_or_mediator='PPARG',action='decreased PPARG mRNA with reduced alcohol-induced adipogenesis; not direct binding or receptor antagonism',experimental_context='marrow stromal cell culture and Kunming mouse alcohol osteonecrosis model',functional_endpoint='adipogenesis, osteocalcin/ALP, histological osteonecrosis',direction_within_context='supports puerarin-alcohol-ONFH biological rationale; PPARG transcript decrease in marrow context',dose_duration='culture 0.09 mol/L ethanol + 0.01 mg/mL puerarin; mouse 46% spirits 20 mL/kg gavage + puerarin 0.5 g/kg intramuscular daily; endpoints 4/6/8/10 months',original_study_id='PMID18350350;10.1007/s11999-008-0178-7',source_url='https://pmc.ncbi.nlm.nih.gov/articles/PMC2311465/',evidence_level='primary_fulltext_web_verified',analysis_role='disease-specific prior experiment; mechanism context, not new target relation',overlap_with_SRP361778='NO_DIFFERENT_STUDY',source_previously_seen='new_v8_fulltext_check',limitations='No endothelial-selective perturbation; no downloadable transcriptome identified; no femoral head collapse in source model; high-dose injection is not dietary extract exposure; not novel discovery of puerarin preventing alcohol ONFH.'),
 dict(evidence_id='E19',compound='Daidzein|Daidzin',target_or_mediator='whole transcriptome',action='direct compound exposure',experimental_context='MCF-7 human breast cancer cells',functional_endpoint='published log2(compound FPKM/control FPKM)',direction_within_context='numeric compound-specific response available; biological direction assessed only in this context',dose_duration='10 uM 72 h versus 0.1% DMSO',original_study_id='GSE226627;PRJNA940837',source_url='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE226627',evidence_level='official_metadata_and_downloaded_published_tables',analysis_role='descriptive cross-cell-type compound response; independent of ONFH and PPARG-knockdown study',overlap_with_SRP361778='NO_DIFFERENT_STUDY',source_previously_seen='prior_audit; new_v8_numeric_export',limitations='Two treated libraries per compound and three controls but only aggregate columns published. No replicate inference; NaNs not zero; 29 ambiguous gene identifier rows excluded without guessed repair; exact aggregation formula unreported.'),
 dict(evidence_id='E20',compound='Daidzein',target_or_mediator='published filtered gene subset',action='direct compound exposure',experimental_context='MCF-7 human breast cancer cells',functional_endpoint='group-specific filtered TPM tables and raw paired-end reads',direction_within_context='raw data available for future re-quantification; present filtered tables unsuitable for unbiased program scoring',dose_duration='24 h; 10 uM per associated experimental protocol, exact daidzein dose not independently stated in own sample treatment field',original_study_id='GSE277758;PRJNA1163890',source_url='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE277758',evidence_level='official_metadata_and_downloaded_tables_and_run_manifest',analysis_role='preserved executable follow-on route',overlap_with_SRP361778='NO_DIFFERENT_STUDY',source_previously_seen='prior_audit; new_v8_mapping',limitations='Daidzein 520 genes, DMSO 1976, only 343 shared. DMSO a/b/c to GSM set1/2/3 not explicitly resolved. Six exact runs total 31.60 GB compressed; not downloaded this round.'),
]
direction=pd.concat([direction,pd.DataFrame(extra)],ignore_index=True)
save(direction,'direction_evidence_complete_v8.tsv')

# All original activity records remain available, including unmapped and censored
# values. MAOA|MAOB is a composite assignment, never two independent experiments.
save(activity,'pharmacology_record_inventory_573.tsv')
expanded=[]
for _,r in activity.iterrows():
 for gene in r.gene_symbols.split('|'):
  if gene in set(genes.gene):
   row=r.to_dict();row['candidate_gene']=gene
   row['composite_target_mapping']=bool('|' in r.gene_symbols)
   expanded.append(row)
save(pd.DataFrame(expanded),'mapped_pharmacology_gene_records.tsv')

corepairs=set((r.compound_name,g) for _,r in core.iterrows() for g in r.gene_symbols.split('|'))
rows=[]
for compound in ['Puerarin','Daidzin','Daidzein']:
 for _,f in genes.iterrows():
  gene=f.gene
  a=activity[(activity.compound_name==compound)&activity.gene_symbols.apply(lambda x:gene in x.split('|'))]
  dc=direction[direction.compound.apply(lambda x:compound in x.split('|') or x.startswith(compound+';'))&direction.target_or_mediator.apply(lambda x:gene in x.split('|'))]
  tg=direction[(direction.target_or_mediator==gene)&~direction.compound.apply(lambda x:compound in x.split('|') or x.startswith(compound+';'))]
  source_ids=join(a.document_pmid.apply(lambda x:x.removesuffix('.0')))
  endpoints=join(a.standard_type+' '+a.standard_relation+' '+a.standard_value+' '+a.standard_units)
  # Mechanism calls rely on an assay's actual description or curated functional
  # study; affinity endpoints alone never imply agonism/antagonism.
  descriptions=' '.join(a.assay_description).lower()
  mechanism='unresolved'
  if compound=='Daidzein' and gene in ['PPARA','PPARG']: mechanism='receptor_activation_in_reporter_and_HUVEC_antagonist_experiment'
  elif compound=='Daidzein' and gene in ['ESR1','ESR2']: mechanism='binding_and_context_dependent_transactivation; binding_IC50_not_antagonism'
  elif compound=='Daidzein' and gene=='HDAC6': mechanism='biochemical_inhibition_tau_custom_peptide_substrate'
  elif compound=='Daidzin' and gene in ['ALDH2','ALDH1B1','ALDH1A2']: mechanism='biochemical_enzyme_inhibition'
  elif gene in ['CA1','CA2','CA4','CA7','CA12'] and len(a): mechanism='carbonic_anhydrase_inhibition_assay; retain_exact_or_censored_Ki'
  elif len(a) and 'inhibition of' in descriptions: mechanism='inhibition_assay_present; context_and_endpoint_details_in_record_inventory'
  if not len(a) and not len(dc): status='unknown_no_mapped_activity_or_curated_direction_in_current_inventory'
  elif not len(a) and len(dc) and not (compound=='Daidzein' and gene in ['PPARA','PPARG']):status='context_or_mediator_evidence_only_no_direct_binding_claim'
  elif (compound,gene) in corepairs:status='original_human_endpoint_core_retained_without_positive_thresholding'
  elif compound=='Daidzein' and gene in ['PPARA','PPARG']:status='prespecified_literature_extension_before_state_results'
  else:status='mapped_activity_audit_only; strength_not_inferred_from_presence'
  val=response.loc[gene,compound] if compound in response.columns and gene in response.index else np.nan
  row={'compound':compound,'gene':gene,'candidate_gene_layer':f.candidate_layer,'pair_evidence_status':status,
   'parent_molecule_chembl_id':join(activity[activity.compound_name==compound].parent_molecule_chembl_id),
   'botanical_identity_source':'PMID15015267: HPLC in Pueraria lobata root; no composition measurement of users own extract',
   'compound_test_material_identity':'Most pharmacology uses named compound; GSE226627 soy-compound material; molecular identity transfers, extraction provenance does not',
   'mapped_activity_record_count':len(a),'human_primary_endpoint_record_count':int((a.human_primary_endpoint_metadata_screen_pass=='True').sum()),
   'activity_ids':join(a.activity_id),'assay_ids':join(a.assay_chembl_id),'original_PMIDs':source_ids,'original_DOIs':join(a.document_doi),
   'document_types':join(a.document_type),'measured_species_status':join(a.measured_species_status),'assay_organisms':join(a.assay_organism),
   'assay_cell_types':join(a.assay_cell_type),'assay_tissues':join(a.assay_tissue),'assay_types':join(a.assay_type_from_activity),
   'reported_endpoints_with_relations':endpoints,'action_direction':mechanism,
   'compound_target_direction_evidence_ids':join(dc.evidence_id),'compound_target_direction_contexts':join(dc.experimental_context),'compound_target_direction_within_context':join(dc.direction_within_context),
   'other_target_perturbation_context_ids':join(tg.evidence_id),'other_target_perturbation_contexts':join(tg.experimental_context),
   'direct_compound_response_matrix':'GSE226627 aggregate log2response; cross-cell-type descriptive only' if compound in ['Daidzein','Daidzin'] else 'not_identified_in_current_audit',
   'GSE226627_target_transcript_log2response':val,'GSE226627_target_transcript_status':'finite' if np.isfinite(val) else 'unavailable_not_zero_not_inactive',
   'independent_target_perturbation_matrix':'GSE206927 PPARG siRNA in human valvular EC; not compound exposure' if gene=='PPARG' else 'not_acquired_for_this_target',
   'independent_tissue_background':'GSE60332 hydrocortisone human bone microvascular EC; not alcohol',
   'disease_discovery_overlap':'Pharmacology/compound response/PPARG KD/GSE60332 differ from SRP361778; expression cohort itself is discovery source',
   'DTI_training_overlap':'not_reassessed_in_v8; existing HDAC6 original assay cannot be called independent model validation',
   'uncertainty':'Missing records are unknown; no arbitrary score; transcript response is not target binding, protein activity, exposure or efficacy; retain assay censoring and composite mapping.'}
  rows.append(row)
matrix=pd.DataFrame(rows);assert len(matrix)==96 and not matrix.duplicated(['compound','gene']).any()
save(matrix,'all_compound_target_evidence_96.tsv')

clinical=[]
data=[('ONFH1','Alcohol-induced ONFH','ARCO 3A',57,'Male'),('ONFH2','Alcohol-induced ONFH','ARCO 3A',36,'Male'),('ONFH3','Alcohol-induced ONFH','ARCO 3A',46,'Male'),('ONFH4','Alcohol-induced ONFH','ARCO 4',54,'Male'),('ONFH5','Alcohol-induced ONFH','ARCO 4',43,'Male'),('ONFH6','Alcohol-induced ONFH','ARCO 4',43,'Male'),('HOA1','Hip osteoarthritis secondary to hip dysplasia','KL 3',64,'Female'),('HOA2','Hip osteoarthritis secondary to hip dysplasia','KL 4',56,'Female'),('HOA3','Hip osteoarthritis secondary to hip dysplasia','KL 4',54,'Female'),('FNF1','Femoral neck fracture','Garden 4',67,'Male'),('FNF2','Femoral neck fracture','Garden 4',62,'Male')]
for donor,diagnosis,stage,age,sex in data:
 clinical.append({'donor':donor.lower(),'original_sample_ID':donor,'diagnosis':diagnosis,'stage':stage,'age':age,'sex':sex,'alcohol_etiology':'confirmed_source_diagnosis' if donor.startswith('ONFH') else 'not_reported_for_comparator', 'eligibility_alcohol_exposure':'at least 300 g ethanol/week for more than 6 months, cohort-level Methods criterion' if donor.startswith('ONFH') else 'not_applicable','precollapse_or_prevention_cohort':False,'source':'10.1038/s42003-022-03271-6; Supplementary Table 1, PDF page 11','source_url':'https://www.nature.com/articles/s42003-022-03271-6','source_local_file':'source_cache/SRP361778_supplementary_information.pdf','source_pdf_page':11,'same_as_discovery_cohort':True})
save(pd.DataFrame(clinical),'SRP361778_clinical_donor_audit.tsv')

official=json.loads((B/'source_cache/ethanol_endothelial_gds_summaries.json').read_text(encoding='utf-8'))['result']
hits=[]
for uid in official['uids']:
 r=official[uid]
 hits.append({'uid':uid,'accession':r.get('accession',''),'title':r.get('title',''),'summary':r.get('summary',''),'sample_count':r.get('n_samples',''),'pubmed_ids':join(r.get('pubmedids',[])),'search_role':'search_hit_not_automatically_eligible'})
save(pd.DataFrame(hits),'alcohol_endothelial_official_search_hits.tsv')

registry=[
('SRP361778','Human femoral-head EC/stromal cells; 6 alcohol ONFH','existing processed per-donor single-cell matrices','confirmed primary disease anchor; ARCO3A/4, no pre-collapse prevention','same discovery source','https://www.nature.com/articles/s42003-022-03271-6'),
('GSE60332','Human FNF bone microvascular EC; hydrocortisone','v7 downloaded full 8 paired log2 ratios','bone endothelial external stress background; not alcohol','independent study','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60332'),
('PMID33058231','HUVEC 5/50 mM ethanol transcriptomics','primary abstract verified; no GEO accession identified from accessible source','strong biological match but numerical reuse unresolved; no absence-of-effect claim','different study; matrix unavailable in current audit','https://pubmed.ncbi.nlm.nih.gov/33058231/'),
('GSE247416','Human postmortem dlPFC;36 AUD+37 controls; includes endothelial nuclei','official family metadata downloaded; raw count archive public; no EC matrix extracted this round','usable future cross-organ alcohol-associated EC background; donor and cell identity mapping required; not causal alcohol experiment','independent cohort; no ONFH overlap identified','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE247416'),
('GSE348250','E18 mouse cortex during prenatal alcohol exposure and miR150 inhibition','official Esummary verified; cortex bulk','developmental and mixed tissue; unsuitable substitute for adult bone EC','independent; species/tissue mismatch','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE348250'),
('GSE175396','Human hepatocytes on Liver-Chip co-cultured with Kupffer/LSEC;0.08-0.16% ethanol48h','official metadata verified','RNA assay is hepatocyte not isolated LSEC; not an endothelial validation matrix','independent; different assayed cell','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE175396'),
('GSE333389/GSE333391','Alcohol-associated hepatitis; platelet-derived S100A9 and endotheliopathy','official metadata verified','primarily platelet/megakaryocytic experimental framework; cannot treat as direct ethanol-bone EC data','independent; cellular assay qualification needed','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE333389'),
('GSE278662','Human alcohol-associated hepatitis liver Visium;2AH+2controls','official metadata verified','spatial mixed-cell spots; endothelial deconvolution not direct bone EC validation','independent; organ/assay mismatch','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE278662'),
('PMID42743242','HCAEC/HUVEC ethanol5-100mM plus cytokine/hypoxia; mouse moderate/binge','primary abstract and public preprint read; no transcriptome accession identified','dose-dependent opposing EndMT effects; functional context, not numeric whole-program validation','independent study; not ONFH','https://pubmed.ncbi.nlm.nih.gov/42743242/'),
]
save(pd.DataFrame(registry,columns=['source_id','context','availability_checked','fit_and_limitation','independence','url']),'alcohol_endothelial_dataset_registry.tsv')

prior=[
('2022','10.1038/s42003-022-03271-6','ACKR1-negative bone EC PPARG_extended regulon already reported','same discovery data; not independent confirmation','source_cache/PMC8987047.xml'),
('2026','PMC13094281','Type R EC enriched in PPARG; PDK4 metabolic/angiogenic program','secondary analysis of same underlying ONFH dataset; cannot count repeated cohort as external validation','source_cache/PMC13094281.xml'),
('2004','PMID15068509','Daidzein ER/PPAR activation and dose-dependent osteogenic/adipogenic divergence','rationale for cell-context-specific target prioritization, not a newly discovered receptor','source_cache/PMID15068509.json'),
('2008','PMID18350350','Puerarin reduced alcohol-induced marrow adipogenesis and osteonecrosis in source mouse model','rationale already exists; endothelial state/compound comparison is application extension, not first prevention report','https://pmc.ncbi.nlm.nih.gov/articles/PMC2311465/'),
]
save(pd.DataFrame(prior,columns=['year','source_id','established_prior_finding','implication','verified_source']),'prior_art_and_cell_context.tsv')

frozen={name:digest(B/'processed'/name) for name in ['GSE226627_gene_log2response.tsv.gz','GSE226627_response_metadata.tsv','compound_matrix_processing_audit.json']}
summary={'all_target_gene_count':len(genes),'all_compound_count':3,'all_candidate_pair_rows':len(matrix),'total_chembl_records_retained':len(activity),'mapped_unique_activity_records':activity[activity.gene_symbols!=''].activity_id.nunique(),'mapped_expanded_gene_rows':len(expanded),'unmapped_activity_records_retained':int((activity.gene_symbols=='').sum()),'no_missing_as_negative':True,'no_arbitrary_target_score':True,'frozen_compound_inputs_sha256':frozen,'clinical_donors_verified':len(clinical),'alcohol_ONFH_verified':6,'ARCO3A':3,'ARCO4':3,'clinical_pdf_sha256':digest(B/'source_cache/SRP361778_supplementary_information.pdf'),'clinical_pdf_page':11,'prior_freeze_sha256':digest(V7/'frozen_candidate_genes.tsv'),'activity_inventory_source_sha256':digest(SOURCE),'no_cloud_connection':True,'original_sources_reused_distinct_study_count_not_row_count':True}
(B/'application_evidence_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(summary,ensure_ascii=False,indent=2))
