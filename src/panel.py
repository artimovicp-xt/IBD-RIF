# IBD-associated transcription and endometrial receptivity
# Original author: Peter Artimovič
# SPDX-License-Identifier: GPL-3.0-only

from pathlib import Path
import numpy as np,pandas as pd
O=Path('out');V=Path('Revision_2026-11-15')


prior=pd.read_csv('ERA_genepanel_DiazGimeno2011_Table1.csv',header=None)[0].unique()
cw=pd.read_table('ERA_Table1_symbol_crosswalk.tsv')
historical=pd.read_csv('ERA_genepanel.csv',header=None)[0]
assert historical.equals(cw.historical_input) and list(prior)==list(cw.Table1_symbol) and len(prior)==238 and (historical!=prior).sum()==9
genes=pd.read_csv('IBD_intersect_ERA_panel.tsv',sep='\t').Symbol.tolist()
raw=pd.read_csv('GSE106602_SpainRIF_rawcounts.csv',sep=';').groupby('Symbol',sort=False).sum()
meta=pd.read_csv('metadata_LH7.csv',index_col=0)
assert list(raw)==list(meta.index)
X=np.log2(1+raw.div(raw.sum())*1e6).T
y=(meta.condition=='RIF').astype(int).values
era=[g for g in prior if g in raw.index[raw.sum(axis=1)>=10]]
assert len(era)==209 and len(set(genes))==21 and set(genes)<=set(era)
def save(a,name):a.to_csv(O/(name+'.tsv'),sep='\t',index=False)
