# IBD-associated transcription and endometrial receptivity
# Original author: Peter Artimovič
# SPDX-License-Identifier: GPL-3.0-only

suppressPackageStartupMessages({library(GSVA);library(BiocParallel);library(AnnotationDbi);library(org.Hs.eg.db)})
root<-normalizePath('.',winslash='/');rev<-file.path(root,'Revision_2026-11-15');ref<-file.path(rev,'references')
source(file.path(ref,'xCell.R'));load(file.path(ref,'xCell.data.rda'));BiocParallel::register(BiocParallel::SerialParam())
out<-file.path(root,'out/xCell');dir.create(out,showWarnings=FALSE)
candidate<-read.delim('IBD_intersect_ERA_panel.tsv')$Symbol
for(tissue in c('endometrium','colon')) {

  id<-if(tissue=='endometrium')'GSE106602' else 'GSE165512'
  fs<-list.files(ref,pattern=paste0('^',id,'_norm_counts_TPM_.*gz$'),full.names=TRUE)
  if(!length(fs))stop('Source TPM unavailable: ',id)
  tab<-read.delim(gzfile(fs[1]),check.names=FALSE);geneid<-as.character(tab[[1]])
  if(tissue=='endometrium') {
    wanted<-rownames(read.csv(file.path(root,'metadata_LH7.csv'),row.names=1))
  }else {
    m<-read.delim(file.path(root,'Analysis/results/GSE165512_heatmap/GSE165512_target5_metadata.tsv'));wanted<-m$sample_id
  }
  stopifnot(!anyDuplicated(wanted),all(wanted%in%names(tab)))
  xp<-as.matrix(tab[,wanted,drop=FALSE]);storage.mode(xp)<-'double'
  stopifnot(all(is.finite(xp)),all(xp>=0),!anyDuplicated(geneid))
  totals<-colSums(xp)
  write.table(data.frame(sample_id=wanted,TPM_sum=totals),file.path(out,paste0(tissue,'_TPM_QC.tsv')),sep='\t',quote=FALSE,row.names=FALSE)
  if(any(abs(totals-1e6)>1000))stop('Unexpected TPM column sums')
  symbols<-mapIds(org.Hs.eg.db,keys=geneid,keytype='ENTREZID',column='SYMBOL',multiVals='first')
  keep<-!is.na(symbols)&nzchar(symbols)
  xp<-rowsum(xp[keep,,drop=FALSE],symbols[keep],reorder=FALSE)
  # Keep supplied xCell signatures and calibration unchanged; omit targets from input.
  xp<-xp[!rownames(xp)%in%candidate,,drop=FALSE]
  score<-xCellAnalysis(xp,rnaseq=TRUE,parallel.sz=1)
  stopifnot(is.matrix(score)||is.data.frame(score))
  write.table(data.frame(cell_type=rownames(score),score,check.names=FALSE),file.path(out,paste0(tissue,'_scores.tsv')),sep='\t',quote=FALSE,row.names=FALSE)
  sel<-intersect(c('Epithelial cells','Fibroblasts','Endothelial cells','ImmuneScore'),rownames(score))
  vals<-t(score[sel,,drop=FALSE]);vals<-vals[,apply(vals,2,sd)>0,drop=FALSE]
  stopifnot(ncol(vals)>=2)
  pc<-prcomp(vals,center=TRUE,scale.=TRUE)
  write.table(data.frame(sample_id=rownames(vals),vals,PC1=pc$x[,1],PC2=pc$x[,2],check.names=FALSE),file.path(out,paste0(tissue,'_covariates.tsv')),sep='\t',quote=FALSE,row.names=FALSE)
  write.table(data.frame(PC=seq_along(pc$sdev),variance=pc$sdev^2/sum(pc$sdev^2)),file.path(out,paste0(tissue,'_PC_variance.tsv')),sep='\t',quote=FALSE,row.names=FALSE)
  write.table(data.frame(compartment=sel),file.path(out,paste0(tissue,'_prespecified_compartments.tsv')),sep='\t',quote=FALSE,row.names=FALSE)
}
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
