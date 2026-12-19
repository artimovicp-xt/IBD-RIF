# IBD-associated transcription and endometrial receptivity
# Original author: Peter Artimovič
# SPDX-License-Identifier: GPL-3.0-only

from bench import *
from scipy.stats import fisher_exact
from scipy.stats.contingency import odds_ratio
def book(n,i=0):return pd.read_excel(f'Revision_IBD_poslane/Supplementary/Supplementary_Dataset_S{n}.xlsx',sheet_name=i)
ann=pd.read_table(V/'summary/frozen_colon_annotation.tsv').set_index('GeneID').Symbol
def de(n):
 a=pd.read_table(O/f'DE/{n}_unadjusted.tsv')
 return a.set_index(a.feature_id.map(ann)).loc[lambda b:b.index.notna()]
def sig(a):return set(a.index[(a.padj<.05)&(a.log2FoldChange.abs()>1)])
u,c,x=map(de,['UC_vs_Control','CD_vs_Control','CD_vs_UC'])
a=u.groupby(level=0).log2FoldChange.first();b=c.groupby(level=0).log2FoldChange.first()
common={g for g in sig(u)&sig(c) if a[g]*b[g]>0}
filtered=common-sig(x)
assert set(book(1).iloc[:,0])==filtered and filtered&set(prior)==set(genes)
print(len(common),len(filtered),common&set(prior)^common&set(historical))
sub=[];comparisons=[]
for k,ss in enumerate([filtered,common]):
 panel=sorted(ss&set(prior));strict=(d.padj<.05)&(d.log2FoldChange.abs()>1)
 n=len(panel);hit=int(strict.loc[panel].sum())
 t=[[hit,n-hit],[strict.sum()-hit,len(d)-n-strict.sum()+hit]]
 r=odds_ratio(t);ci=r.confidence_interval()
 sub.append(['with filter' if k==0 else 'without filter',len(ss),n,hit,r.statistic,ci.low,ci.high,fisher_exact(t).pvalue,';'.join(panel)])
assert set(panel)==set(book(10).iloc[1,-1].split(';'))
save(pd.DataFrame(sub,columns=book(10).columns),'subtype')
source=cw.copy();source['represented']=source.Table1_symbol.isin(era);source['candidate']=source.Table1_symbol.isin(genes);source['without_filter']=source.Table1_symbol.isin(panel)
save(source,'ERA_source')
for name,pool in [('R2',era),('R1',[g for g in historical if g in d.index])]:
 def simulate(g):
  rng=np.random.default_rng(20260709)
  ids=np.array([rng.choice(len(pool),len(g),replace=False) for _ in range(10000)])
  idx=np.vstack(([pool.index(i) for i in g],ids))
  assert (np.diff(np.sort(idx),axis=1)>0).all()
  p=d.loc[pool].padj.to_numpy()[idx];l=d.loc[pool].log2FoldChange.to_numpy()[idx]
  return np.stack([(p<.05).sum(1),((p<.05)&(abs(l)>1)).sum(1),abs(l).mean(1),np.median(abs(l),axis=1),l.mean(1),-np.log10(p).sum(1)])
 s=book(3,1)
 for i,z in enumerate(simulate(genes)):
  q=z[0];v=z[1:]
  vals=[q,v.mean(),*np.quantile(v,[.5,.025,.975]),100*(v<=q).mean(),(1+(v>=q).sum())/10001]
  if name=='R1':assert np.allclose(vals,s.iloc[i,1:8].astype(float)),(i,vals)
  s.iloc[i,1:8]=vals;s.iloc[i,-2]=len(pool)
 save(s,name+'_size21')
 w=book(10,1)
 for i,z in enumerate(simulate(panel)[1:3]):
  q=z[0];v=z[1:];vals=[q,v.mean(),(1+(v>=q).sum())/10001]
  print(name,i,vals,flush=True)
  if name=='R1':assert np.allclose(vals,w.iloc[i,-3:].astype(float),atol=1e-12)
  w.iloc[i,-3:]=vals;w.iloc[i,2]=len(pool)
 save(w,name+'_size23')
 for f in ['benchmark','ml_summary','balance']:
  ref=pd.read_table(Path('reference')/('prior_sensitivity' if name=='R2' else '')/(f+'.tsv'))
  if name=='R1':save(ref,'historical_'+f)
for i,n in enumerate(['performance','paired']):save(book(4,i),n)
save(cw.loc[historical!=prior].iloc[:,:3].set_axis(['position','R1','Table1'],axis=1),'impact')
print(sub)
