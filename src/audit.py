# IBD-associated transcription and endometrial receptivity
# Original author: Peter Artimovič
# SPDX-License-Identifier: GPL-3.0-only

from bench import *
import hashlib,sys,importlib.metadata as im
from scipy.stats import fisher_exact
H=Path(__file__).parent

m=pd.read_table(O/'ml.tsv');p=pd.read_table(O/'oof.tsv');ref=pd.read_table('Analysis/results/repeated_oof_predictions.tsv')
assert abs(p.p-ref['Logistic regression']).max()<1e-12
print('OOF max delta',abs(p.p-ref['Logistic regression']).max());assert list(p['sample'])==list(ref.sample_id)
assert all(len(set(g.split(',')))==21 and set(g.split(','))<=set(era) for g in m.genes)
for r in pd.read_table(O/'folds.tsv').itertuples():
 a,b,c=[set(x.split(',')) for x in [r.train,r.validation,r.test]]
 assert not (a&b or b&c or a&c) and a|b|c==set(X.index)
rows=[]
for k in ['AUC','AP','Brier']:
 q=m[k][0];v=m[k][1:];hits=sum(v>=q) if k!='Brier' else sum(v<=q)
 rows.append([k,q,v.mean(),*v.quantile([.025,.5,.975]),100*((v<q).mean()+.5*(v==q).mean()),hits,(hits+1)/1001,np.sqrt(hits/1000*(1-hits/1000)/1000)])
save(pd.DataFrame(rows,columns='metric observed mean low median high mid_percentile tail_hits P MCSE'.split()),'ml_summary');print(rows)
a=pd.read_table(O/'benchmark.tsv');b=pd.read_table(O/'R2_size21.tsv')
assert np.allclose(a.iloc[:3,[2,3,4,5,6,7]],b.iloc[:3,[1,2,4,3,5,7]],atol=1e-12)
assert np.allclose(a.iloc[:6,2:],a.iloc[6:,2:])
for r in pd.read_table(O/'exact.tsv').itertuples():assert np.isclose(fisher_exact([[r.a,r.b],[r.c,r.d]]).pvalue,r.two,atol=1e-14)
s=pd.read_table(O/'R2_GEO_sample_manifest.tsv')
s['pair']=s.title.str.extract(r'^(F\d+)LHplus[27]$',expand=False).where(s.GEO=='GSE158958')
assert s[s.retained].pair.value_counts().eq(2).sum()==11
s['group']=s.group.fillna(s['disease state:ch1']).fillna(s['condition:ch1'])
s['context']=s.GEO.map({'GSE305811':'P+5 endometrium','GSE111974':'mid-secretory endometrium','GSE103465':'control LH+7 / RIF 7 days after oocyte recovery'})
save(s,'R2_GEO_sample_manifest')

(O/'python_version.txt').write_text(sys.version)
print(s.groupby('GEO').retained.sum())
for file in (O/'DE').glob('*adjusted.tsv'):
 a=pd.read_table(file);b=pd.read_table(V/'pathway_xCell/DE'/file.name)
 assert a.feature_id.equals(b.feature_id)
 print(file.name,(a.log2FoldChange-b.log2FoldChange).abs().max(),(a.padj-b.padj).abs().max())
