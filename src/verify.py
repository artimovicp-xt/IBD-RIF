# IBD-associated transcription and endometrial receptivity
# Original author: Peter Artimovič
# SPDX-License-Identifier: GPL-3.0-only

from bench import *
from scipy.stats.contingency import odds_ratio
def book(n,i=0):return pd.read_excel(f'Revision_IBD_poslane/Supplementary/Supplementary_Dataset_S{n}.xlsx',sheet_name=i)
s=book(2).set_index('gene symbol');assert set(s.index)==set(genes)
assert np.allclose(s.iloc[:,7],d.loc[s.index].log2FoldChange)
strict=lambda l,p:(p<.05)&(abs(l)>1)
ann=pd.read_table(V/'summary/frozen_colon_annotation.tsv').set_index('GeneID').Symbol
def estimates(label, model='unadjusted'):
 w=pd.read_table(O/f'DE/{label}_{model}.tsv').set_index('feature_id')
 if not label.startswith('RIF'):
  w.index=w.index.map(ann)
 return w[~w.index.duplicated()].reindex(s.index)
t=pd.DataFrame(index=s.index)
for key,label in [('UC','UC_vs_Control'),('CD','CD_vs_Control'),('RIF','RIF_vs_fertile'),
                  ('phase','Fertile_LH7_vs_Fertile_LH2'),('ART','ART_LH7_vs_Fertile_LH7')]:
 w=(pd.read_table(O/f'{label}.tsv').set_index('Symbol').reindex(s.index)
    if key in ['phase','ART'] else estimates(label))
 t[key]=w.log2FoldChange
 t[key+'_BH']=w.padj
t['discovery']=strict(t.RIF,t.RIF_BH)
assert (np.sign(t.UC)==np.sign(t.CD)).all()
t['direction']=np.where(t.RIF*t.UC>0,'same','opposite')
save(t[t.discovery].reset_index(),'directions')
a=book(8);sets={}
for n,b in a.groupby('contrast'):
 b=estimates(n,'adjusted')
 t[n+' adjusted LFC']=b.log2FoldChange
 t[n+' adjusted BH']=b.padj
 sets[n]=set(b.index[strict(b.log2FoldChange,b.padj)])
print(sets)
ext=[]
for n in ['GSE111974','GSE103465','GSE305811']:
 if n=='GSE305811':
  ids=pd.read_table(V/'external/GSE305811/fixed21_replication_P5.tsv').set_index('Ensembl').gene_symbol
  b=pd.read_table(O/'P5.tsv').set_index('Ensembl').sort_values('baseMean',ascending=False)
  b.index=b.index.map(ids)
  b=b[~b.index.duplicated()].reindex(t.index)
  l,p=b.log2FoldChange,b.padj
 else:
  b=pd.read_table(O/f'{n}.tsv').set_index('Gene_symbol').reindex(t.index)
  l,p=b.logFC,b['adj.P.Val']
 ref=book(7,n).set_index('gene symbol').loc[t.index]
 for v,col in [(l,'log2FoldChange' if n=='GSE305811' else 'logFC'),(p,'Whole-universe FDR (primary)')]:
  np.testing.assert_allclose(v,ref[col],rtol=1e-9,atol=1e-12,equal_nan=True)
 u=pd.DataFrame(dict(cohort=n,LFC=l,BH=p,available=p.notna(),FDR=p<.05,external_strict=strict(l,p),same=l*t.RIF>0,discovery=t.discovery))
 u['replication']=u.external_strict&u.same&u.discovery
 print(n,u.index[u.external_strict].tolist(),u.index[u.replication].tolist(),u.index[~u.available].tolist())
 ext.append(u.reset_index());t[n]=l;t[n+' BH']=p;t[n+' direction']=np.sign(l)
save(pd.concat(ext),'external');save(t.loc[['SPP1','TCN1','GPX3','C4BPA']].reset_index(),'evidence')
print(t[t.discovery].groupby('direction').size())
uc,cd,rif=[next(v for k,v in sets.items() if k.startswith(n) and 'vs_UC' not in k) for n in ('UC','CD','RIF')]
sets.update(retained_RIF=rif&set(t.index[t.discovery]),both_colon=uc&cd,three=uc&cd&rif)
save(pd.DataFrame([[k,len(v),', '.join(sorted(v))] for k,v in sets.items()],columns=['category','count','genes']),'retention')
f=pd.read_table(O/'fisher.tsv')
for i,r in f.iterrows():
 o=odds_ratio(np.array([[r.a,r.b],[r.c,r.d]],int));f.loc[i,['conditional','CI_low','CI_high']]=[o.statistic,*o.confidence_interval()]
save(f,'exact')
for i in [0,1]:save(book(3,i),'S3_'+str(i))
manifest=[]
for n,path in [('165512','audit/GSE165512_sample_selection'),('106602','audit/GSE106602_sample_selection'),('158958','summary/GSE158958_sample_selection'),('111974','external/GSE111974/included_samples'),('103465','external/GSE103465/included_samples'),('305811','external/GSE305811/sample_selection')]:
 b=pd.read_table(V/(path+'.tsv')).rename(columns={'sample_id':'geo_accession','included':'retained'})
 if 'retained' not in b:
  b=b.merge(pd.read_table(V/f'external/GSE{n}/metadata_1.tsv')[['geo_accession','platform_id']],on='geo_accession',validate='1:1');b['retained']=True
 if n=='158958':
  b=b.merge(pd.read_table('Analysis/results/GSE158958_IBERA/selected_samples.tsv')[['geo_accession','group']],how='left')
 if n=='106602':b['group']=b.geo_accession.map(meta.condition)
 b['GEO']='GSE'+n
 manifest.append(b[[c for c in b if c in ['GEO','geo_accession','title','platform_id','retained','exclusion_reason','group','source_name_ch1'] or c.endswith(':ch1')]])
 print(n,len(b),b.retained.sum())
save(pd.concat(manifest),'R2_GEO_sample_manifest')
