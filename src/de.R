# IBD-associated transcription and endometrial receptivity
# Original author: Peter Artimovič
# SPDX-License-Identifier: GPL-3.0-only

suppressPackageStartupMessages(library(DESeq2))
root <- normalizePath('.',winslash='/'); rev <- file.path(root,'Revision_2026-11-15')
out <- file.path(root,'out'); dir.create(file.path(out,'DE'),recursive=TRUE,showWarnings=FALSE)
diagnostics <- list()
fit <- function(cts,meta,num,den,label,cov) {
  if(length(commandArgs(TRUE)) && !label %in% commandArgs(TRUE))return(invisible(NULL))
  m <- meta[meta$condition %in% c(num,den),,drop=FALSE]
  stopifnot(!anyDuplicated(rownames(m)),!anyDuplicated(colnames(cts)),all(rownames(m)%in%colnames(cts)),!anyDuplicated(cov$sample_id),all(rownames(m)%in%cov$sample_id))
  rownames(cov)<-cov$sample_id
  m$PC1<-cov[rownames(m),'PC1'];m$PC2<-cov[rownames(m),'PC2'];m$condition<-factor(m$condition,levels=c(den,num))
  x<-cts[,rownames(m),drop=FALSE];stopifnot(all(is.finite(x)),all(x>=0),all(x==round(x)),all(is.finite(m$PC1)),all(is.finite(m$PC2)))
  x<-x[rowSums(x)>=10,,drop=FALSE]
  for(a in c(FALSE,TRUE)) {
    tag<-if(a)'adjusted' else 'unadjusted';dest<-file.path(out,'DE',paste0(label,'_',tag,'.tsv'))
    design<-if(a)~PC1+PC2+condition else ~condition;mm<-model.matrix(design,m)
    stopifnot(qr(mm)$rank==ncol(mm),identical(rownames(m),colnames(x)))
    diagnostics[[paste(label,tag)]]<<-data.frame(contrast=label,model=tag,n=nrow(m),numerator=sum(m$condition==num),denominator=sum(m$condition==den),prefilter_genes=nrow(x),rank=qr(mm)$rank,residual_df=nrow(m)-ncol(mm),condition_number=kappa(mm))
    write.table(data.frame(sample_id=rownames(m),m[,c('condition','PC1','PC2')]),file.path(out,'DE',paste0(label,'_design.tsv')),sep='\t',quote=FALSE,row.names=FALSE)

    cat(format(Sys.time()),label,tag,'n=',ncol(x),'genes=',nrow(x),'\n');flush.console()
    d<-DESeq(DESeqDataSetFromMatrix(x,m,design),quiet=TRUE)
    r<-as.data.frame(results(d,contrast=c('condition',num,den),alpha=0.1));r$feature_id<-rownames(r)
    write.table(r,dest,sep='\t',quote=FALSE,row.names=FALSE,na='NA')
  }
}
p<-file.path(root,'Analysis/results/GSE165512_heatmap')
d<-read.delim(gzfile(file.path(p,'GSE165512_raw_counts_GRCh38.p13_NCBI.tsv.gz')),check.names=FALSE)
m<-read.delim(file.path(p,'GSE165512_metadata.tsv'),check.names=FALSE)
m<-m[tolower(m[['tissue:ch1']])=='colon' & m$geo_accession%in%names(d),,drop=FALSE];rownames(m)<-m$geo_accession
m$condition<-unname(c('Healthy'='Control','Ulcerative colitis'='UC',"Chrohn's Disease"='CD')[m[['disease state:ch1']]])
stopifnot(all(table(factor(m$condition,levels=c('Control','UC','CD')))==c(31,40,37)))
x<-as.matrix(d[,rownames(m)]);rownames(x)<-as.character(d[[1]])
cov<-read.delim(file.path(root,'out/xCell/colon_covariates.tsv'),check.names=FALSE)
for(pair in list(c('UC','Control'),c('CD','Control'),c('CD','UC')))fit(x,m,pair[1],pair[2],paste(pair,collapse='_vs_'),cov)
d<-read.csv(file.path(root,'GSE106602_SpainRIF_rawcounts.csv'),sep=';',check.names=FALSE)
x<-rowsum(as.matrix(d[-1]),d[[1]],reorder=FALSE);m<-read.csv(file.path(root,'metadata_LH7.csv'),row.names=1)
stopifnot(nrow(m)==35,sum(m$condition=='RIF')==19,sum(m$condition=='F')==16)
fit(x,m,'RIF','F','RIF_vs_fertile',read.delim(file.path(root,'out/xCell/endometrium_covariates.tsv'),check.names=FALSE))
write.table(do.call(rbind,diagnostics),file.path(out,paste0(commandArgs(TRUE)[1],'_diagnostics.tsv')),sep='\t',quote=FALSE,row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,paste0(commandArgs(TRUE)[1],'_session.txt')))
