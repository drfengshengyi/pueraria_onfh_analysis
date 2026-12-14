#!/usr/bin/env Rscript
options(stringsAsFactors=FALSE, warn=1)
suppressPackageStartupMessages({library(Matrix); library(jsonlite); library(digest)})
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
decode_path <- function(x) {
 if(startsWith(x,'base64:')) { x <- rawToChar(jsonlite::base64_dec(sub('^base64:','',x))); Encoding(x)<-'UTF-8' }
 x
}
args <- vapply(args,decode_path,character(1))
root <- normalizePath(args[1],winslash='/',mustWork=TRUE)
out <- normalizePath(args[2],winslash='/',mustWork=TRUE)
utc <- function() format(Sys.time(),'%Y-%m-%dT%H:%M:%SZ',tz='UTC')
json <- function(x,p) write_json(x,p,pretty=TRUE,auto_unbox=TRUE,na='null',null='null',digits=12)
tsv <- function(x,p) write.table(x,p,sep='\t',row.names=FALSE,quote=FALSE,na='NA',fileEncoding='UTF-8')
sha <- function(p) digest(file=p,algo='sha256',serialize=FALSE)
donors <- c(paste0('onfh',1:6),'fnf1','fnf2')
panels <- list(ec=c('PECAM1','CDH5','CLDN5','VWF','EMCN','ESAM','KDR','ENG'),
 core=c('PECAM1','CDH5','CLDN5','VWF','EMCN','ESAM','KDR'),
 immune=c('PTPRC','LST1','TYROBP','CD3D','CD79A'),
 mural=c('RGS5','PDGFRB','CSPG4','MCAM','ACTA2','TAGLN'),
 mesenchymal=c('COL1A1','COL1A2','DCN','LUM','COL3A1','PDGFRA'))
protocol <- list(version='uniform_ec_identity_v1',frozen_before_matrix_read_utc=utc(),donors=donors,
 marker_panels=panels,source='Figshare 19243722 v1 provided processed integer count matrices; not FASTQ reprocessing',
 qc_base='n_gene >= 200 & n_gene <= 6000 & pct_mt <= 20; recompute and require exact consistency with supplied flags',
 qc_strict='n_gene >= 500 & n_gene <= 5000 & pct_mt <= 10',
 detection='original integer count > 0',score='per-cell mean log1p(count * 10000 / total_count) across all genes in each supplied panel',
 strong_immune='PTPRC detected AND immune panel detected >= 2',
 mural_dominant='mural panel detected >= 3 AND mural mean log1p CP10k > ec mean log1p CP10k',
 mesenchymal_dominant='mesenchymal panel detected >= 3 AND mesenchymal mean log1p CP10k > ec mean log1p CP10k',
 main='qc_base AND ec_detected >= 3 AND core_detected >= 2 AND NOT strong_immune AND NOT mural_dominant AND NOT mesenchymal_dominant',
 broad='qc_base AND ec_detected >= 2 AND core_detected >= 1 AND NOT strong_immune AND NOT(mural_detected >= 3 AND ec_detected <= 2) AND NOT(mesenchymal_detected >= 3 AND ec_detected <= 2)',
 old='qc_base AND author_endothelial AND ec_detected >= 2 AND NOT strong_immune AND NOT(mural_detected >= 3 AND ec_detected <= 2); exact previous ONFH counts required',
 mixed_lineage_flag='ec_detected >= 3 AND (immune_detected >= 2 OR mural_detected >= 3 OR mesenchymal_detected >= 3); flag only, not a computational doublet classification',
 exported_cells='union(main,broad,old), all satisfy qc_base; main selection independent of diagnosis, age, stage and author label',
 biological_caution='Heuristic identity support; not validated new cell identities. Dominant mesenchymal exclusion may remove genuine transition biology; broad subset retains such cells where eligible for sensitivity.',
 features='All supplied genes if identical sets; otherwise explicit observed intersection with presence table. No missing gene zero-fill. Missing required panel genes causes stop.',
 analysis_unit='donor',normalization_exported=FALSE,thresholds_adjusted_after_results=FALSE)
if(file.exists(file.path(out,'protocol.json'))) {
 frozen <- read_json(file.path(out,'protocol.json'),simplifyVector=TRUE)
 protocol$frozen_before_matrix_read_utc <- frozen$frozen_before_matrix_read_utc
 if(!identical(toJSON(protocol,auto_unbox=TRUE),toJSON(frozen,auto_unbox=TRUE))) stop('Existing frozen protocol differs; no rule overwrite permitted')
} else json(protocol,file.path(out,'protocol.json'))
protocol_sha <- sha(file.path(out,'protocol.json'))
writeLines(protocol_sha,file.path(out,'protocol.sha256'))
writeLines(capture.output(sessionInfo()),file.path(out,'R_sessionInfo.txt'))
source_manifest <- list(); features <- list(); mlist <- list(); mdlist <- list(); allqc <- list(); sums <- list(); avail <- list()
expected <- c(onfh1=1212,onfh2=52,onfh3=377,onfh4=57,onfh5=562,onfh6=277)
for(d in donors) {
 cat(utc(),'Reading',d,'\n'); flush.console()
 p <- file.path(root,'execution_v2/data/figshare_19243722/rds',paste0(d,'.rds'))
 q <- file.path(root,'execution_v2/single_cell/per_donor',paste0(d,'_all_cell_qc.csv.gz'))
 mat <- readRDS(p)
 if(!inherits(mat,'sparseMatrix')) stop('Expected sparse matrix: ',d)
 if(!inherits(mat,'dgCMatrix')) mat <- as(mat,'dgCMatrix')
 stopifnot(!anyNA(mat@x),all(is.finite(mat@x)),all(mat@x>=0),all(mat@x==round(mat@x)))
 stopifnot(!is.null(rownames(mat)),!is.null(colnames(mat)),!anyDuplicated(rownames(mat)),!anyDuplicated(colnames(mat)))
 missing <- setdiff(unique(unlist(panels)),rownames(mat))
 if(length(missing)) stop('Missing supplied panel genes; not zero-filled: ',paste(missing,collapse=','))
 source_manifest[[d]] <- list(donor_id=d,counts_file=p,counts_bytes=file.info(p)$size,counts_sha256=sha(p),
   source_qc_file=q,qc_bytes=file.info(q)$size,qc_sha256=sha(q),n_genes=nrow(mat),n_cells=ncol(mat),n_nonzero=length(mat@x))
 qc <- read.csv(gzfile(q),check.names=FALSE)
 stopifnot(!anyDuplicated(qc$cell_id),setequal(qc$cell_id,paste(d,colnames(mat),sep=':')))
 qc <- qc[match(paste(d,colnames(mat),sep=':'),qc$cell_id),,drop=FALSE]
 stopifnot(identical(qc$barcode,colnames(mat)),all(qc$donor_id==d))
 totals <- Matrix::colSums(mat); detected <- Matrix::colSums(mat>0)
 mt <- 100*Matrix::colSums(mat[grepl('^MT-',rownames(mat)),,drop=FALSE])/totals
 stopifnot(isTRUE(all.equal(as.numeric(totals),qc$n_count,check.attributes=FALSE)),
   identical(as.integer(detected),as.integer(qc$n_gene)),max(abs(mt-qc$pct_mt),na.rm=TRUE)<1e-8)
 base <- detected>=200 & detected<=6000 & mt<=20
 strict <- detected>=500 & detected<=5000 & mt<=10
 stopifnot(identical(as.logical(base),as.logical(qc$qc_base)),identical(as.logical(strict),as.logical(qc$qc_strict)))
 md <- qc[,c('cell_id','donor_id','barcode','n_count','n_gene','pct_mt','author_endothelial','qc_base','qc_strict')]
 for(n in names(panels)) {
   pm <- mat[panels[[n]],,drop=FALSE]
   md[[paste0(n,'_detected')]] <- as.integer(Matrix::colSums(pm>0))
   for(j in seq_len(ncol(pm))) {
     if(pm@p[j+1]>pm@p[j]) { ix <- seq.int(pm@p[j]+1L,pm@p[j+1]); pm@x[ix] <- log1p(pm@x[ix]*10000/totals[j]) }
   }
   md[[paste0(n,'_score')]] <- Matrix::colSums(pm)/length(panels[[n]])
 }
 for(g in unique(unlist(panels))) md[[paste0('detected_',g)]] <- as.numeric(mat[g,])>0
 md$flag_strong_immune <- md$detected_PTPRC & md$immune_detected>=2
 md$flag_mural_dominant <- md$mural_detected>=3 & md$mural_score>md$ec_score
 md$flag_mesenchymal_dominant <- md$mesenchymal_detected>=3 & md$mesenchymal_score>md$ec_score
 md$flag_mixed_lineage <- md$ec_detected>=3 & (md$immune_detected>=2 | md$mural_detected>=3 | md$mesenchymal_detected>=3)
 md$analysis_keep <- md$qc_base & md$ec_detected>=3 & md$core_detected>=2 & !md$flag_strong_immune & !md$flag_mural_dominant & !md$flag_mesenchymal_dominant
 md$broad_identity_keep <- md$qc_base & md$ec_detected>=2 & md$core_detected>=1 & !md$flag_strong_immune & !(md$mural_detected>=3 & md$ec_detected<=2) & !(md$mesenchymal_detected>=3 & md$ec_detected<=2)
 md$old_identity_keep <- md$qc_base & md$author_endothelial & md$ec_detected>=2 & !md$flag_strong_immune & !(md$mural_detected>=3 & md$ec_detected<=2)
 md$export_keep <- md$analysis_keep | md$broad_identity_keep | md$old_identity_keep
 if(d %in% names(expected)) stopifnot(sum(md$old_identity_keep)==expected[[d]])
 md$analysis_qc_strict_keep <- md$analysis_keep & md$qc_strict
 stopifnot(all(!md$export_keep | md$qc_base),!anyNA(md$export_keep))
 features[[d]] <- rownames(mat)
 tmp <- mat[,md$export_keep,drop=FALSE]; colnames(tmp) <- md$cell_id[md$export_keep]
 mlist[[d]] <- tmp; mdlist[[d]] <- md[md$export_keep,,drop=FALSE]; allqc[[d]] <- md
 av <- data.frame(donor_id=d,panel=rep(names(panels),lengths(panels)),gene=unlist(panels,use.names=FALSE),supplied=TRUE)
 avail[[d]] <- av
 sums[[d]] <- data.frame(donor_id=d,source_cells=nrow(md),qc_base=sum(md$qc_base),author_ec=sum(md$author_endothelial),author_ec_qc_base=sum(md$author_endothelial & md$qc_base),
   analysis_keep=sum(md$analysis_keep),analysis_qc_strict_keep=sum(md$analysis_qc_strict_keep),broad_identity_keep=sum(md$broad_identity_keep),old_identity_keep=sum(md$old_identity_keep),export_keep=sum(md$export_keep),
   main_author=sum(md$analysis_keep & md$author_endothelial),main_nonauthor=sum(md$analysis_keep & !md$author_endothelial),
   main_mixed_flag=sum(md$analysis_keep & md$flag_mixed_lineage),qc_base_strong_immune=sum(md$qc_base & md$flag_strong_immune),
   qc_base_ec3_mural_dominant=sum(md$qc_base & md$ec_detected>=3 & md$flag_mural_dominant),qc_base_ec3_mesenchymal_dominant=sum(md$qc_base & md$ec_detected>=3 & md$flag_mesenchymal_dominant))
 print(sums[[d]]); flush.console()
 rm(mat,tmp,pm,qc,md); invisible(gc())
}
all_features <- Reduce(union,features); common <- Reduce(intersect,features)
presence <- data.frame(gene=all_features)
for(d in donors) presence[[d]] <- all_features %in% features[[d]]
tsv(presence,file.path(out,'feature_presence.tsv'))
tsv(do.call(rbind,avail),file.path(out,'panel_gene_availability.tsv'))
same_set <- all(vapply(features,function(x)setequal(x,features[[1]]),logical(1)))
mat <- do.call(cbind,lapply(mlist,function(x)x[common,,drop=FALSE]))
md <- do.call(rbind,mdlist); rownames(md)<-NULL
stopifnot(identical(colnames(mat),md$cell_id),!anyDuplicated(md$cell_id),all(md$qc_base),!anyNA(mat@x))
# Donor covariates are joined only after the identity decisions have been made.
donor_meta <- read.csv(file.path(root,'供者清单_v1.csv'),fileEncoding='UTF-8-BOM')
for(n in c('disease','stage','sex','age_years')) md[[n]] <- donor_meta[[n]][match(md$donor_id,donor_meta$donor_id)]
md$matrix_column_1based <- seq_len(nrow(md))
Matrix::writeMM(mat,file.path(out,'counts.mtx'))
tsv(data.frame(matrix_row_1based=seq_along(common),gene=common),file.path(out,'gene_metadata.tsv'))
tsv(md,file.path(out,'cell_metadata.tsv'))
writeLines(md$cell_id,file.path(out,'barcodes.tsv'))
qcon <- gzfile(file.path(out,'all_cell_identity_decisions.csv.gz'),'wt'); write.csv(do.call(rbind,allqc),qcon,row.names=FALSE); close(qcon)
donor_summary <- do.call(rbind,sums); rownames(donor_summary)<-NULL
write.csv(donor_summary,file.path(out,'donor_summary.csv'),row.names=FALSE,fileEncoding='UTF-8')
json(source_manifest,file.path(out,'source_manifest.json'))
stopifnot(identical(protocol_sha,sha(file.path(out,'protocol.json'))))
# Streaming gzip is an upload copy; counts.mtx remains available and unchanged.
inc <- file(file.path(out,'counts.mtx'),'rb'); ouc <- gzfile(file.path(out,'counts.mtx.gz'),'wb',compression=6)
repeat { chunk <- readBin(inc,what='raw',n=1048576L); if(!length(chunk)) break; writeBin(chunk,ouc) }
close(inc); close(ouc)
validation <- list(status='completed',completed_utc=utc(),protocol_sha256=protocol_sha,source_donors=donors,
 all_counts_finite_nonnegative_integer=TRUE,all_qc_recomputed_consistent=TRUE,old_onfh_count_reproduced=sum(donor_summary$old_identity_keep[1:6])==2537,
 all_source_feature_sets_identical=same_set,feature_union=length(all_features),features_exported=length(common),missing_genes_zero_filled=FALSE,
 matrix_shape_genes_by_cells=dim(mat),matrix_nonzero=length(mat@x),all_zero_genes_retained=sum(Matrix::rowSums(mat)==0),
 exported_cells=nrow(md),main_cells=sum(md$analysis_keep),broad_cells=sum(md$broad_identity_keep),old_cells=sum(md$old_identity_keep),
 all_exported_cells_qc_base=all(md$qc_base),matrix_metadata_order_exact=identical(colnames(mat),md$cell_id),
 protocol_unchanged=TRUE,identity_not_independently_validated=TRUE,doublet_algorithm_performed=FALSE)
json(validation,file.path(out,'validation.json'))
paths <- list.files(out,full.names=TRUE); paths <- paths[!dir.exists(paths) & !basename(paths) %in% c('run.log','output_manifest_sha256.csv')]
manifest <- data.frame(file=basename(paths),bytes=unname(file.info(paths)$size),sha256=vapply(paths,sha,character(1)))
write.csv(manifest,file.path(out,'output_manifest_sha256.csv'),row.names=FALSE,fileEncoding='UTF-8')
cat(toJSON(validation,auto_unbox=TRUE,pretty=TRUE),'\n')
