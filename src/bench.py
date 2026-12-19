# IBD-associated transcription and endometrial receptivity
# Original author: Peter Artimovič
# SPDX-License-Identifier: GPL-3.0-only

from panel import *
d=pd.read_table(O/'DE/RIF_vs_fertile_unadjusted.tsv',index_col='feature_id')
d.index.name='Symbol'
assert era==[g for g in prior if g in d.index]
assert len(era)==209 and set(genes)<=set(era) and d.loc[era].padj.notna().all()
print(len(prior),len(d),len(era),len(genes),d.padj.count(),set(genes)-set(era),flush=True)

if __name__=='__main__':
 results=[];diag=[];f=[]
 for tag,u in [('full',d),('eligible',d.dropna(subset=['padj']))]:
  e=[g for g in era if g in u.index];c=[g for g in genes if g in e];ci=np.array([e.index(g) for g in c])
  ctrl=X.loc[y==0,e];z=np.array([ctrl.mean(),ctrl.std()]).T
  z=(z-z.mean(0))/z.std(0)
  lab=5*pd.qcut(z[:,0],5,labels=False,duplicates='drop')+pd.qcut(z[:,1],5,labels=False,duplicates='drop')
  strata=[(np.where(lab==i)[0],sum(lab[ci]==i)) for i in np.unique(lab[ci])]
  a=u.padj<.05;b=a&(u.log2FoldChange.abs()>1)
  for n,s in [('FDR',a),('strict',b)]:
   k=int(s.loc[c].sum());f.append([tag,n,k,len(c)-k,s.sum()-k,len(u)-len(c)-s.sum()+k])
  t=np.array([a.loc[e],b.loc[e],u.loc[e].log2FoldChange.abs()]).T.astype(float)
  def score(i):return np.column_stack((t[i,:2].sum(1),np.nanmean(t[i,2],1)))
  obs=score(ci[None,:])[0]
  for matched in [False,True]:
   rng=np.random.default_rng(20261217 if matched else 20260709)
   ix=np.array([np.concatenate([rng.choice(pool,k,False) for pool,k in strata]) if matched else rng.choice(len(e),len(c),False) for _ in range(10000)])
   assert (np.diff(np.sort(ix),axis=1)>0).all()
   vals=score(ix);freq=np.bincount(ix.flatten(),minlength=len(e))/ix.size
   name=tag+('_matched' if matched else '_size')
   save(pd.DataFrame(np.c_[vals,z[ix].mean(1)-z[ci].mean(0)],columns=['FDR','strict','absolute','mean_delta','sd_delta']),name)
   save(pd.DataFrame(dict(gene=e,stratum=lab,mean_z=z[:,0],sd_z=z[:,1],candidate=np.isin(e,c),inclusion=freq*len(c))),name+'_pool')
   diag.append([name,len(u),len(e),len(c),sum(freq>0),1/(freq@freq),len(np.unique(np.sort(ix),axis=0)),sum(k for pool,k in strata if len(pool)==k) if matched else 0,*((freq@z)-z[ci].mean(0))])
   for n,v,q in zip(['FDR','strict','absolute'],vals.T,obs):results.append([name,n,q,v.mean(),*np.quantile(v,[.025,.5,.975]),(1+sum(v>=q))/10001])
 for name,rows,cols in [('benchmark',results,'design metric observed mean low median high P'),('balance',diag,'design universe ERA panel used effective distinct forced mean_delta sd_delta'),('cells',f,'design metric a b c d')]:
  df=pd.DataFrame(rows,columns=cols.split());print(df);save(df,name)
