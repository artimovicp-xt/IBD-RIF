# IBD-associated transcription and endometrial receptivity
# Original author: Peter Artimovič
# SPDX-License-Identifier: GPL-3.0-only

from pathlib import Path
import pandas as pd,numpy as np
O=Path('out');V=Path('Revision_2026-11-15')
rows=[]
def check(f,g,key='feature_id',cols='log2FoldChange padj'):
 try:
  def read(p):return pd.read_table(p,low_memory=False).set_index(key.split()).sort_index()
  a,b=read(f),read(g)
  assert a.index.equals(b.index),'keys differ'
  if f.name=='all_ORA_results.tsv':
   assert len(a)==103919 and a.index.is_unique
   for col in ['Count','GeneRatio','BgRatio','significant']:
    assert a[col].equals(b[col]),col
   assert a.geneID.map(lambda s: sorted(s.split('/'))).equals(b.geneID.map(lambda s: sorted(s.split('/'))))
  delta=[]
  for k in cols.split():
   assert a[k].isna().equals(b[k].isna()),'NA mismatch'
   assert a[k].notna().any(),f'no comparable values for {k}'
   diff=(a[k]-b[k]).abs().max()
   if k.startswith('PC'):diff=min(diff,(a[k]+b[k]).abs().max())
   delta.append(diff)
  verdict='Exactly reproduced' if max(delta)==0 else ('Reproduced within documented numerical tolerance' if max(delta)<1e-8 else 'Not reproduced')
  rows.append([f.name,verdict,len(a),cols,str(list(map(float,delta))),str(g)])
 except Exception as e:rows.append([f.name,'Not verifiable from available materials',0,cols,str(e),str(g)])
for g in (V/'pathway_xCell/DE').glob('*adjusted.tsv'):check(O/'DE'/g.name,g)
for n in ['GSE111974','GSE103465']:check(O/(n+'.tsv'),V/f'external/{n}/limma_RIF_vs_fertile_all.tsv','Gene_symbol','logFC adj.P.Val')
check(O/'P5.tsv',V/'external/GSE305811/DESeq2_RIF_vs_control_P5_all.tsv','Ensembl')
for n in ['Fertile_LH7_vs_Fertile_LH2','ART_LH7_vs_Fertile_LH7','ART_LH7_vs_Fertile_LH2']:check(O/(n+'.tsv'),Path(f'Analysis/results/GSE158958_IBERA/DESeq2_{n}_all.tsv'),'Symbol')
for n in ['colon','endometrium']:check(O/f'xCell/{n}_covariates.tsv',V/f'xCell_TPM/{n}_covariates.tsv','sample_id','PC1 PC2')
check(O/'pathways/all_ORA_results.tsv',V/'pathway_xCell/all_ORA_results.tsv','analysis model universe_policy database ID','pvalue p.adjust')

for r in pd.read_table(O/'model_QC.tsv').itertuples():
 rows.append([r.model,'Reproduced within documented numerical tolerance' if r.max_OOF_error<1e-12 else 'Not reproduced',35,'OOF probability',r.max_OOF_error,'repeated_oof_predictions.tsv'])
if (O/'R1_bridge.tsv').exists():
 for r in pd.read_table(O/'R1_bridge.tsv').itertuples(index=False,name=None):
  rows.append([r[0],'Exactly reproduced' if r[3] and r[2]==0 else ('Reproduced within documented numerical tolerance' if r[3] else 'Not reproduced'),r[1],'R1 numerical bridge',r[2],'R1_bridge.tsv'])
df=pd.DataFrame(rows,columns=['component','verdict','rows','statistics','max_abs_difference_or_note','reference'])
df.to_csv(O/'R2_reproducibility_verification.tsv',sep='\t',index=False)
print(df.iloc[:17,[0,4]].to_string(index=False))
assert len(list((V/'pathway_xCell/DE').glob('*adjusted.tsv')))==8
assert not df.verdict.str.startswith('Not').any(),df[df.verdict.str.startswith('Not')]
