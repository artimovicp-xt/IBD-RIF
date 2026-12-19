# IBD-associated transcription and endometrial receptivity
# Original author: Peter Artimovič
# SPDX-License-Identifier: GPL-3.0-only

from pathlib import Path
import pandas as pd,numpy as np
o=Path('out')
for name in ['benchmark','ml','folds','oof','balance','full_size','full_matched']:
 a=pd.read_table(o/(name+'.tsv'));b=pd.read_table('reference/prior_sensitivity/'+name+'.tsv')
 pd.testing.assert_frame_equal(a,b,rtol=1e-12,atol=1e-12)
assert len(pd.read_table(o/'model_fits.tsv'))==100
assert pd.read_table(o/'model_QC.tsv').iloc[:,1:3].max().max()<1e-12
assert pd.read_table(o/'candidate_ORA.tsv').retained.sum()==0
for f in Path('expected').glob('*.tsv'):
 pd.testing.assert_frame_equal(pd.read_table(o/f.name),pd.read_table(f),rtol=1e-9,atol=1e-12)
print('Verified final R2 results')
