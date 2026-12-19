# IBD-associated transcription and endometrial receptivity
# Original author: Peter Artimovič
# SPDX-License-Identifier: GPL-3.0-only

suppressPackageStartupMessages({library(AnnotationDbi);library(org.Hs.eg.db);library(clusterProfiler);library(ReactomePA)})
root<-normalizePath('.',winslash='/');rev<-file.path(root,'Revision_2026-11-15');out<-file.path(root,'out/pathways')
dir.create(file.path(out,'DE'),recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(out,'ORA'),showWarnings=FALSE);dir.create(file.path(out,'gene_sets'),showWarnings=FALSE)
wr<-function(x,p)write.table(x,file.path(out,p),sep='\t',quote=FALSE,row.names=FALSE,na='NA')
rd<-function(p)read.delim(p,check.names=FALSE,stringsAsFactors=FALSE)
annot<-rd(file.path(rev,'summary/frozen_colon_annotation.tsv')); stopifnot(!anyDuplicated(annot$GeneID))
sig<-function(d)unique(d$Symbol[!is.na(d$padj)&d$padj<.05&abs(d$log2FoldChange)>1&!is.na(d$Symbol)&nzchar(d$Symbol)])
bg<-function(d)unique(d$Symbol[!is.na(d$padj)&!is.na(d$Symbol)&nzchar(d$Symbol)])
sets<-list();universes<-list();tables<-list();counts<-list();changes<-list()
for(model in c('unadjusted','adjusted')) {
  dd<-list()
  for(label in c('UC_vs_Control','CD_vs_Control','CD_vs_UC','RIF_vs_fertile')) {
    d<-rd(file.path(root,'out/DE',paste0(label,'_',model,'.tsv')))
    d$Symbol<-if(label=='RIF_vs_fertile')d$feature_id else annot$Symbol[match(d$feature_id,annot$GeneID)]
    dd[[label]]<-d;tables[[paste(label,model,sep='_')]]<-d
    wr(d,paste0('DE/',label,'_',model,'_annotated.tsv'))
    counts[[paste(label,model)]]<-data.frame(contrast=label,model=model,prefilter=nrow(d),nonmissing_P=sum(!is.na(d$pvalue)),nonmissing_FDR=sum(!is.na(d$padj)),strict_DE_features=sum(!is.na(d$padj)&d$padj<.05&abs(d$log2FoldChange)>1),strict_DE_symbols=length(sig(d)),up=sum(!is.na(d$padj)&d$padj<.05&d$log2FoldChange>1),down=sum(!is.na(d$padj)&d$padj<.05&d$log2FoldChange< -1))
    sets[[paste(label,model,sep='_')]]<-sig(d);universes[[paste(label,model,sep='_')]]<-bg(d)
  }
  u<-dd$UC_vs_Control;c<-dd$CD_vs_Control
  common<-intersect(sig(u),sig(c));common<-setdiff(common,sig(dd$CD_vs_UC))
  common<-common[vapply(common,function(s) any(u$log2FoldChange[u$Symbol==s&!is.na(u$Symbol)] * c$log2FoldChange[c$Symbol==s&!is.na(c$Symbol)][1]>0,na.rm=TRUE),logical(1))]
  sets[[paste0('common_IBD_',model)]]<-common
  universes[[paste0('common_IBD_',model)]]<-union(bg(u),bg(c))
}
wr(do.call(rbind,counts),'DEG_counts.tsv')
for(label in c('UC_vs_Control','CD_vs_Control','CD_vs_UC','RIF_vs_fertile')) {
  u<-tables[[paste0(label,'_unadjusted')]];a<-tables[[paste0(label,'_adjusted')]]
  stopifnot(identical(u$feature_id,a$feature_id))
  us<-sig(u);as<-sig(a);common<-intersect(us,as)
  v<-data.frame(contrast=label,feature_id=u$feature_id,Symbol=u$Symbol,unadjusted_log2FC=u$log2FoldChange,adjusted_log2FC=a$log2FoldChange,unadjusted_FDR=u$padj,adjusted_FDR=a$padj)
  v$unadjusted_strict<-!is.na(v$unadjusted_FDR)&v$unadjusted_FDR<.05&abs(v$unadjusted_log2FC)>1
  v$adjusted_strict<-!is.na(v$adjusted_FDR)&v$adjusted_FDR<.05&abs(v$adjusted_log2FC)>1
  v$same_direction<-sign(v$unadjusted_log2FC)==sign(v$adjusted_log2FC)
  wr(v,paste0('DE/',label,'_comparison.tsv'))
  changes[[label]]<-data.frame(contrast=label,unadjusted_DE_symbols=length(us),adjusted_DE_symbols=length(as),overlap=length(common),lost=length(setdiff(us,as)),gained=length(setdiff(as,us)),jaccard=length(common)/length(union(us,as)),baseline_DE_sign_reversals=sum(v$unadjusted_strict&!v$same_direction,na.rm=TRUE),retained_DE_sign_reversals=sum(v$unadjusted_strict&v$adjusted_strict&!v$same_direction,na.rm=TRUE),log2FC_spearman=cor(u$log2FoldChange,a$log2FoldChange,method='spearman',use='complete.obs'))
}
u<-sets$common_IBD_unadjusted;a<-sets$common_IBD_adjusted
changes$common_IBD<-data.frame(contrast='common_IBD',unadjusted_DE_symbols=length(u),adjusted_DE_symbols=length(a),overlap=length(intersect(u,a)),lost=length(setdiff(u,a)),gained=length(setdiff(a,u)),jaccard=length(intersect(u,a))/length(union(u,a)),baseline_DE_sign_reversals=NA,retained_DE_sign_reversals=NA,log2FC_spearman=NA)
wr(do.call(rbind,changes),'DEG_overlap_summary.tsv')
# Preserve the original one-to-many SYMBOL mapping policy (all unique Entrez IDs).
allsyms<-unique(unlist(universes,use.names=FALSE));mp<-suppressMessages(AnnotationDbi::select(org.Hs.eg.db,keys=allsyms,keytype='SYMBOL',columns='ENTREZID'))
wr(mp,'symbol_to_entrez_mapping.tsv')
map<-function(s)unique(na.omit(mp$ENTREZID[mp$SYMBOL%in%s]))
ora<-list();mappingqc<-list()
for(label in c('UC_vs_Control','CD_vs_Control','common_IBD','RIF_vs_fertile')) for(model in c('unadjusted','adjusted')) {
  key<-paste(label,model,sep='_');s<-sets[[key]];b<-universes[[key]]
  wr(data.frame(Symbol=s),paste0('gene_sets/',key,'_DEG.tsv'));wr(data.frame(Symbol=b),paste0('gene_sets/',key,'_universe.tsv'))
  for(policy in c('model_specific','fixed_intersection')) {
    ub<-if(policy=='model_specific')b else intersect(universes[[paste0(label,'_unadjusted')]],universes[[paste0(label,'_adjusted')]])
    g<-map(intersect(s,ub));univ<-map(ub)
    mappingqc[[paste(key,policy)]]<-data.frame(analysis=label,model=model,universe_policy=policy,input_symbols=length(s),universe_symbols=length(ub),mapped_input_entrez=length(g),mapped_universe_entrez=length(univ))
    for(db in c('GO_BP','Reactome')) {
      fname<-paste(label,model,policy,db,sep='__');dest<-file.path(out,'ORA',paste0(fname,'.tsv'))
      {
        cat(format(Sys.time()),'ORA',fname,'\n');flush.console()
        obj<-if(db=='GO_BP')enrichGO(gene=g,universe=univ,OrgDb=org.Hs.eg.db,keyType='ENTREZID',ont='BP',pAdjustMethod='BH',pvalueCutoff=1,qvalueCutoff=1,readable=TRUE,minGSSize=10,maxGSSize=500) else enrichPathway(gene=g,universe=univ,organism='human',pAdjustMethod='BH',pvalueCutoff=1,qvalueCutoff=1,readable=TRUE,minGSSize=10,maxGSSize=500)
        stopifnot(!is.null(obj));rr<-obj@result
        wr(rr,paste0('ORA/',fname,'.tsv'))
      }
      rr$analysis<-label;rr$model<-model;rr$universe_policy<-policy;rr$database<-db
      rr$significant<-!is.na(rr$p.adjust)&rr$p.adjust<.05&(is.na(rr$qvalue)|rr$qvalue<=.2)
      ora[[fname]]<-rr
    }
  }
}
wr(do.call(rbind,mappingqc),'mapping_universe_QC.tsv')
allora<-do.call(rbind,ora);wr(allora,'all_ORA_results.tsv')
# Fixed original Figure 4 selection, independent of adjusted results.
spec<-data.frame(panel=c('A','B','C','D'),analysis=c('common_IBD','RIF_vs_fertile','common_IBD','RIF_vs_fertile'),database=c('Reactome','Reactome','GO_BP','GO_BP'),file=c('common_IBD_Reactome.tsv','RIF_strict_DE_Reactome.tsv','common_IBD_GO_BP_simplified.tsv','RIF_strict_DE_GO_BP_simplified.tsv'))
original<-list();fig<-list()
for(i in seq_len(nrow(spec))) {
  z<-rd(file.path(root,'results/enrichment/tables',spec$file[i]));z<-z[!is.na(z$p.adjust)&z$p.adjust<.05,,drop=FALSE];z<-z[order(z$p.adjust,z$pvalue),,drop=FALSE]
  fullfile<-sub('_GO_BP_simplified','_GO_BP_full',spec$file[i],fixed=TRUE)
  full<-rd(file.path(root,'results/enrichment/tables',fullfile));full<-full[!is.na(full$p.adjust)&full$p.adjust<.05,,drop=FALSE]
  full$analysis<-spec$analysis[i];full$database<-spec$database[i];original[[i]]<-full
  top<-head(z,6);top$panel<-spec$panel[i];top$analysis<-spec$analysis[i];top$database<-spec$database[i];fig[[i]]<-top
}
fig<-do.call(rbind,fig);wr(fig,'original_Figure4_terms.tsv')
original<-do.call(rbind,original)
# Compare every originally significant term plus every term significant in either fresh model.
keys<-unique(rbind(original[,c('analysis','database','ID','Description')],allora[allora$universe_policy=='model_specific'&allora$significant,c('analysis','database','ID','Description')]))
compare<-list()
ora_index<-setNames(seq_len(nrow(allora)),paste(allora$analysis,allora$database,allora$ID,allora$universe_policy,allora$model,sep='__'))
for(i in seq_len(nrow(keys))) {
  k<-keys[i,];p<-original[original$analysis==k$analysis&original$database==k$database&original$ID==k$ID,,drop=FALSE]
  v<-data.frame(analysis=k$analysis,database=k$database,term_id=k$ID,term_description=k$Description,Figure4_panel=if(any(fig$analysis==k$analysis&fig$database==k$database&fig$ID==k$ID))paste(unique(fig$panel[fig$analysis==k$analysis&fig$database==k$database&fig$ID==k$ID]),collapse=';') else '',submitted_FDR=if(nrow(p))p$p.adjust[1] else NA_real_)
  for(policy in c('model_specific','fixed_intersection')) for(model in c('unadjusted','adjusted')) {
    idx<-unname(ora_index[paste(k$analysis,k$database,k$ID,policy,model,sep='__')]);t<-if(is.na(idx))allora[FALSE,,drop=FALSE] else allora[idx,,drop=FALSE];pre<-paste(model,policy,sep='_')
    v[[paste0(pre,'_FDR')]]<-if(nrow(t))t$p.adjust[1] else NA_real_
    v[[paste0(pre,'_P')]]<-if(nrow(t))t$pvalue[1] else NA_real_
    v[[paste0(pre,'_count')]]<-if(nrow(t))t$Count[1] else 0L
    v[[paste0(pre,'_GeneRatio')]]<-if(nrow(t))t$GeneRatio[1] else NA_character_
    v[[paste0(pre,'_BgRatio')]]<-if(nrow(t))t$BgRatio[1] else NA_character_
    v[[paste0(pre,'_genes')]]<-if(nrow(t))t$geneID[1] else ''
  }
  uf<-v$unadjusted_model_specific_FDR;af<-v$adjusted_model_specific_FDR
  v$significance_change<-if(is.na(uf)||is.na(af))'Not returned in one model' else if(uf<.05&&af<.05)'Retained' else if(uf<.05)'Lost' else if(af<.05)'Gained' else 'Not significant'
  v$FDR_change_direction<-if(is.na(uf)||is.na(af))'Not assessable' else if(af>uf)'Higher FDR after adjustment' else 'Lower or equal FDR after adjustment'
  compare[[i]]<-v
}
comparison<-do.call(rbind,compare);wr(comparison,'Supplementary_Table_pathway_xCell_comparison.tsv')
wr(comparison[nzchar(comparison$Figure4_panel),],'Figure4_terms_comparison.tsv')
# Shared term contributors are reported irrespective of significance, across both tissues and models.
shared<-intersect(comparison$term_id[comparison$analysis=='common_IBD'],comparison$term_id[comparison$analysis=='RIF_vs_fertile'])
cross<-allora[allora$universe_policy=='model_specific'&allora$analysis%in%c('common_IBD','RIF_vs_fertile')&allora$ID%in%shared,,drop=FALSE]
wr(cross,'shared_term_contributing_genes.tsv')
overlap<-list()
for(id in unique(cross$ID)) for(model in c('unadjusted','adjusted')) {
  z<-cross[cross$ID==id&cross$model==model,,drop=FALSE]
  ibd<-z[z$analysis=='common_IBD',,drop=FALSE];rif<-z[z$analysis=='RIF_vs_fertile',,drop=FALSE]
  if(!nrow(ibd)||!nrow(rif))next
  a<-strsplit(ibd$geneID[1],'/',fixed=TRUE)[[1]];b<-strsplit(rif$geneID[1],'/',fixed=TRUE)[[1]]
  overlap[[paste(id,model)]]<-data.frame(database=z$database[1],term_id=id,term_description=z$Description[1],model=model,IBD_FDR=ibd$p.adjust[1],RIF_FDR=rif$p.adjust[1],IBD_genes=length(a),RIF_genes=length(b),shared_genes_n=length(intersect(a,b)),jaccard=length(intersect(a,b))/length(union(a,b)),shared_genes=paste(sort(intersect(a,b)),collapse='/'),IBD_only=paste(sort(setdiff(a,b)),collapse='/'),RIF_only=paste(sort(setdiff(b,a)),collapse='/'))
}
wr(do.call(rbind,overlap),'shared_pathway_gene_overlap.tsv')
wr(aggregate(significant~analysis+model+universe_policy+database,allora,sum),'ORA_significant_counts.tsv')
writeLines(capture.output(sessionInfo()),file.path(out,'ORA_sessionInfo.txt'))
cat('Enrichment and comparison complete\n')
