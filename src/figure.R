# IBD-associated transcription and endometrial receptivity
# Original author: Peter Artimovič
# SPDX-License-Identifier: GPL-3.0-only

o='out'
rd=function(n)read.delim(file.path(o,paste0(n,'.tsv')))
a=rd('full_size');b=rd('full_matched');m=rd('ml');obs=c(rd('benchmark')$observed[1:3],m$AUC[1])
pdf(file.path(o,'R2_benchmarks.pdf'),width=8,height=6.6,useDingbats=FALSE)
par(mfrow=c(2,2),mar=c(4.1,4.4,1.8,.8),oma=c(2,0,0,0),las=1,bty='l',cex.axis=.86)
cols=c('#246492','#C75B19')
for(i in 1:4){
 x=if(i==4)m$AUC[-1] else a[[i]]
 y=if(i==4)x else b[[i]]
 br=if(i<3)seq(min(x,y)-.5,max(x,y)+.5) else pretty(range(x,y,obs[i]),22)
 h=hist(x,breaks=br,plot=F);k=hist(y,breaks=br,plot=F)
 u=h$counts/length(x);v=k$counts/length(y)
 plot(range(br),c(0,max(u,v)*1.06),type='n',xlab=c('Genes with FDR < 0.05','Genes meeting both criteria','Mean absolute log2 fold change','Internal ROC-AUC')[i],ylab='Proportion of panels')
 for(j in 1:if(i==4)1 else 2)rect(br[-length(br)],0,br[-1],if(j==1)u else v,col=adjustcolor(cols[j],.46),border=cols[j])
 abline(v=obs[i],lwd=2,lty=2);mtext(LETTERS[i],side=3,adj=0,font=2)
}
par(fig=c(0,1,0,1),new=T,mar=rep(0,4),oma=rep(0,4));plot.new()
legend('bottom',horiz=T,bty='n',legend=c('Size only','Expression matched','Observed'),lty=c(1,1,2),lwd=c(5,5,2),col=c(cols,'black'))
dev.off()
