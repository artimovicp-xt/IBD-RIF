# IBD-associated transcription and endometrial receptivity
# Original author: Peter Artimovič
# SPDX-License-Identifier: GPL-3.0-only

from panel import *
from sklearn.metrics import roc_auc_score,average_precision_score,brier_score_loss
SEED=42
def stratified_bootstrap_metrics(y, preds, n_boot=5000):
    y = np.asarray(y)
    preds = {k: np.asarray(v) for k, v in preds.items()}
    neg = np.flatnonzero(y == 0)
    pos = np.flatnonzero(y == 1)
    rng = np.random.default_rng(SEED)
    records = []
    for _ in range(n_boot):
        idx = np.r_[rng.choice(neg, len(neg), replace=True), rng.choice(pos, len(pos), replace=True)]
        rng.shuffle(idx)
        row = {}
        for name, p in preds.items():
            row[(name, "roc_auc")] = roc_auc_score(y[idx], p[idx])
            row[(name, "average_precision")] = average_precision_score(y[idx], p[idx])
            row[(name, "brier")] = brier_score_loss(y[idx], p[idx])
        records.append(row)
    return pd.DataFrame(records)


p=pd.read_table(O/'model_predictions.tsv',index_col=0).loc[X.index]
p['Logistic regression']=pd.read_table(O/'oof.tsv').set_index('sample').loc[X.index].p
q=pd.read_table(O/'performance.tsv').set_index('model')
ref=pd.read_table('Analysis/results/repeated_oof_predictions.tsv').set_index('sample_id').loc[X.index]
assert np.array_equal(p.outcome,y)
b=stratified_bootstrap_metrics(y,{n:p[n] for n in q.index})
rows=[]
for n in q.index:
 delta=abs(p[n]-ref[n]).max()
 assert delta<1e-12
 vals=[]
 for k,f in zip(['roc_auc','average_precision','brier'],[roc_auc_score,average_precision_score,brier_score_loss]):
  vals.extend([f(y,p[n]),*np.quantile(b[n,k],[.025,.975])])
 err=max(abs(np.array(vals)-q.loc[n].iloc[:9].values))
 rows.append([n,delta,err,*vals])
print(rows)
save(pd.DataFrame(rows,columns=['model','max_OOF_error','max_metric_CI_error',*q.columns[:9]]),'model_QC')
assert max(r[2] for r in rows)<1e-12
