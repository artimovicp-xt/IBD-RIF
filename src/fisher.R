# IBD-associated transcription and endometrial receptivity
# Original author: Peter Artimovič
# SPDX-License-Identifier: GPL-3.0-only

o='out'
a=read.delim(file.path(o,'cells.tsv'))
r=do.call(rbind,lapply(seq_len(nrow(a)),function(i){
 m=matrix(as.numeric(a[i,3:6]),2,byrow=T);f=fisher.test(m)
 data.frame(a[i,],OR=f$estimate,lower=f$conf.int[1],upper=f$conf.int[2],two=f$p.value,greater=fisher.test(m,alternative='greater')$p.value)
}))
write.table(r,file.path(o,'fisher.tsv'),sep='\t',quote=F,row.names=F)
if('--fisher-only'%in%commandArgs(TRUE))quit(save='no')
