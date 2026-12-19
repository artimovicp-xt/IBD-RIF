# IBD-associated transcription and endometrial receptivity
# Original author: Peter Artimovič
# SPDX-License-Identifier: GPL-3.0-only

import pandas as pd
from pathlib import Path
o=Path('out')
a=pd.read_table(o/'R2_GEO_sample_manifest.tsv')
assert not a.geo_accession.duplicated().any()
a=a[a.retained].copy()
a.group=a.group.replace({"Chrohn's Disease":"CD","Healthy":"Control","Ulcerative colitis":"UC","F":"Fertile"})
out=[]
for id,case,ref,n in [('165512','UC','Control',71),('165512','CD','Control',68),('165512','CD','UC',77),('106602','RIF','Fertile',35),('158958','Fertile_LH7','Fertile_LH2',22),('158958','ART_LH7','Fertile_LH7',53),('158958','ART_LH7','Fertile_LH2',53),('111974','RIF','Fertile',48),('103465','RIF','Fertile',6),('305811','RIF','control',28)]:
 b=a[(a.GEO=='GSE'+id)&a.group.isin([case,ref])].copy()
 assert len(b)==n
 b['contrast']=case+'_vs_'+ref
 b['numerator']=b.group==case
 out.append(b)
pd.concat(out).to_csv(o/'contrasts.tsv',sep='\t',index=False)
print(a.groupby('GEO').size(),len(a))
