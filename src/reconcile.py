# IBD-associated transcription and endometrial receptivity
# Original author: Peter Artimovič
# SPDX-License-Identifier: GPL-3.0-only

from bench import *
def book(i):return pd.read_excel(f'Revision_IBD_poslane/Supplementary/Supplementary_Dataset_S{i}.xlsx')
ann=pd.read_table(V/'summary/frozen_colon_annotation.tsv').set_index('GeneID').Symbol
def de(n):
 a=pd.read_table(O/f'DE/{n}_unadjusted.tsv')
 return a.set_index(a.feature_id.map(ann)).dropna(subset=['log2FoldChange']).loc[lambda b:b.index.notna()]
def sig(a):return set(a.index[(a.padj<.05)&(a.log2FoldChange.abs()>1)])
u,c,x=map(de,['UC_vs_Control','CD_vs_Control','CD_vs_UC'])
a=u.groupby(level=0).log2FoldChange.first();b=c.groupby(level=0).log2FoldChange.first()
common={g for g in sig(u)&sig(c) if a[g]*b[g]>0}
print('without,with,panels',len(common),len(common-sig(x)),len(common&set(prior)),len((common-sig(x))&set(prior)))
s=book(1);print(s.columns.tolist(),len(s))
assert set(s.iloc[:,0])==common-sig(x)
assert (common-sig(x))&set(prior)==set(genes)
assert set(book(10).iloc[1,-1].split(';'))==common&set(prior)
errors=[]
def check(n,a,b):
 a,b=np.asarray(a,float),np.asarray(b,float)
 errors.append([n,len(a),np.nanmax(abs(a-b)),np.allclose(a,b,atol=1e-12,rtol=1e-9,equal_nan=True)])
for j,z in enumerate([u,c,x]):
 w=z[~z.index.duplicated()].reindex(s.iloc[:,0])
 for i,k in enumerate(['log2FoldChange','padj']):check(s.columns[1+2*j+i],w[k],s.iloc[:,1+2*j+i])
q=book(2).set_index('gene symbol')
for n,idx in [('RIF_vs_fertile',7),('Fertile_LH7_vs_Fertile_LH2',13),('ART_LH7_vs_Fertile_LH7',16)]:
 w=pd.read_table(O/('DE/RIF_vs_fertile_unadjusted.tsv' if idx==7 else n+'.tsv')).set_index('feature_id' if idx==7 else 'Symbol').reindex(q.index)
 check(n,w.log2FoldChange,q.iloc[:,idx]);check(n+' BH',w.padj,q.iloc[:,idx+1+(idx==7)])
for n,r in book(8).groupby('contrast'):
 w=pd.read_table(O/('DE/'+n+'_adjusted.tsv')).set_index('feature_id')
 if not n.startswith('RIF'):w.index=w.index.map(ann)
 w=w[~w.index.duplicated()].reindex(r.Symbol)
 check(n+' adjusted',w.log2FoldChange,r.iloc[:,2]);check(n+' adjusted BH',w.padj,r.iloc[:,3])
for n,r in pd.read_table(O/'external.tsv').groupby('cohort'):
 if n=='GSE305811':
  w=pd.read_table(O/'P5.tsv').set_index('Ensembl')
  w=w.sort_values('baseMean',ascending=False)
  ids=pd.read_table(V/'external/GSE305811/fixed21_replication_P5.tsv').set_index('Ensembl').gene_symbol
  assert ids['ENSG00000112096']=='SOD2'
  w.index=w.index.map(ids)
  w=w[~w.index.duplicated()].reindex(r['gene symbol'])
  check(n,w.log2FoldChange,r.LFC);check(n+' BH',w.padj,r.BH)
  print('missing effect',w.index[w.log2FoldChange.isna()].tolist())
 else:
  w=pd.read_table(O/(n+'.tsv')).set_index('Gene_symbol').reindex(r['gene symbol'])
  check(n,w.logFC,r.LFC);check(n+' BH',w['adj.P.Val'],r.BH)
res=pd.DataFrame(errors,columns=['comparison','N','max_delta','pass'])
save(res,'R1_bridge');print(res.to_string(index=False))
assert res['pass'].all()
for g,z in pd.read_table(O/'R2_GEO_sample_manifest.tsv').groupby('GEO'):
 print(g,z[z.retained].group.value_counts(dropna=False).to_dict(),z[z.retained].platform_id.unique())
print('missing',pd.read_table(O/'external.tsv').groupby('cohort')[['available','FDR','external_strict','same','replication']].sum())
print(book(10).head(2).to_string(index=False)[:500])
