# IBD-associated transcription and endometrial receptivity
# Original author: Peter Artimovič
# SPDX-License-Identifier: GPL-3.0-only

library(clusterProfiler);library(ReactomePA);library(org.Hs.eg.db)
o='out'
run_go <- function(gene_entrez, universe_entrez) {
  if (length(gene_entrez) < 5 || length(universe_entrez) < 20) return(NULL)
  enrichGO(
    gene = gene_entrez,
    universe = universe_entrez,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.20,
    readable = TRUE
  )
}

run_reactome <- function(gene_entrez, universe_entrez) {
  if (length(gene_entrez) < 5 || length(universe_entrez) < 20) return(NULL)
  enrichPathway(
    gene = gene_entrez,
    universe = universe_entrez,
    organism = "human",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.20,
    readable = TRUE
  )
}
wr=function(d,n)write.table(d,file.path(o,paste0(n,'.tsv')),sep='\t',quote=F,row.names=F)
g=read.delim('IBD_intersect_ERA_panel.tsv')$Symbol
r=read.delim('out/DE/RIF_vs_fertile_unadjusted.tsv')
r$Symbol=r$feature_id
a=list()
for(tag in c('primary','historical')){
 p=read.csv(if(tag=='primary') 'ERA_genepanel_DiazGimeno2011_Table1.csv' else 'ERA_genepanel.csv',header=F,fileEncoding='UTF-8-BOM')[,1]
 u=intersect(p,r$Symbol[!is.na(r$padj)])
 print(list(tag,length(u),setdiff(g,u)))
 stopifnot(all(g%in%u),length(u)==if(tag=='primary')209 else 206)
 m=AnnotationDbi::select(org.Hs.eg.db,keys=u,keytype='SYMBOL',columns='ENTREZID')
 wr(m,paste0(tag,'_mapping'))
 b=unique(na.omit(m$ENTREZID));x=unique(na.omit(m$ENTREZID[m$SYMBOL%in%g]))
 for(db in c('GO_BP','Reactome')){
  z=if(db=='GO_BP')run_go(x,b) else run_reactome(x,b)
  t=z@result
  wr(t,paste(tag,db,sep='_'))
  a[[paste(tag,db)]]=data.frame(prior=tag,library=db,symbols=length(u),mapped=length(b),input=length(x),tested=nrow(t),min_BH=min(t$p.adjust),retained=nrow(as.data.frame(z)))
 }
}
wr(do.call(rbind,a),'candidate_ORA')
writeLines(capture.output(sessionInfo()),file.path(o,'candidate_session.txt'))
