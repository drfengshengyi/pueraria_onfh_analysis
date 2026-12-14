suppressPackageStartupMessages({library(Matrix);library(jsonlite);library(digest)})
a <- commandArgs(trailingOnly=TRUE)[1]
p <- rawToChar(base64_dec(a)); Encoding(p)<-'UTF-8'
m <- as(readMM(file.path(p,'counts.mtx')),'CsparseMatrix')
g <- read.delim(file.path(p,'gene_metadata.tsv'),check.names=FALSE)
c <- read.delim(file.path(p,'cell_metadata.tsv'),check.names=FALSE)
pr <- read_json(file.path(p,'protocol.json'),simplifyVector=TRUE)
checks <- c(n_genes=nrow(m)==nrow(g),n_cells=ncol(m)==nrow(c),
 unique_genes=!anyDuplicated(g$gene),unique_cells=!anyDuplicated(c$cell_id),all_integer=all(m@x==round(m@x)),
 all_nonnegative=all(m@x>=0),all_finite=all(is.finite(m@x)),all_qc_base=all(c$qc_base),
 column_order=identical(c$matrix_column_1based,seq_len(nrow(c))),row_order=identical(g$matrix_row_1based,seq_len(nrow(g))),
 main_rule=identical(c$analysis_keep,c$qc_base & c$ec_detected>=3 & c$core_detected>=2 & !c$flag_strong_immune & !c$flag_mural_dominant & !c$flag_mesenchymal_dominant),
 export_union=all(c$analysis_keep | c$broad_identity_keep | c$old_identity_keep),
 no_union_duplicates=nrow(c)==length(unique(c$cell_id)),
 protocol_sha=identical(digest(file=file.path(p,'protocol.json'),algo='sha256',serialize=FALSE),readLines(file.path(p,'protocol.sha256'))))
for(n in names(pr$marker_panels)) {
 ii <- match(pr$marker_panels[[n]],g$gene)
 if(anyNA(ii)) stop('Missing marker in exported common features')
 checks[paste0(n,'_detected_from_counts')] <- identical(as.integer(Matrix::colSums(m[ii,,drop=FALSE]>0)),as.integer(c[[paste0(n,'_detected')]]))
}
old <- c[grepl('^onfh',c$donor_id) & c$old_identity_keep,]
checks['old_onfh_2537'] <- nrow(old)==2537
checks['old_onfh_per_donor'] <- identical(as.integer(table(factor(old$donor_id,levels=paste0('onfh',1:6)))),c(1212L,52L,377L,57L,562L,277L))
counts_from_export <- as.numeric(Matrix::colSums(m))
# Only compare total-count metadata when no feature intersection removed source rows.
v <- read_json(file.path(p,'validation.json'),simplifyVector=TRUE)
if(v$all_source_feature_sets_identical) checks['total_counts_reproduce'] <- isTRUE(all.equal(counts_from_export,c$n_count,check.attributes=FALSE))
answer <- list(status=if(all(checks))'passed' else 'failed',checks=as.list(checks),n_checks=length(checks),n_pass=sum(checks),
 main_by_donor=as.list(table(factor(c$donor_id[c$analysis_keep],levels=pr$donors))),
 completed_utc=format(Sys.time(),'%Y-%m-%dT%H:%M:%SZ',tz='UTC'))
write_json(answer,file.path(p,'independent_validation.json'),auto_unbox=TRUE,pretty=TRUE)
cat(toJSON(answer,auto_unbox=TRUE,pretty=TRUE),'\n')
if(!all(checks)) quit(status=1)
