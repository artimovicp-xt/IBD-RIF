# IBD-associated transcription and endometrial receptivity
# Original author: Peter Artimovič
# SPDX-License-Identifier: GPL-3.0-only

from panel import *
from sklearn.model_selection import RepeatedStratifiedKFold,StratifiedKFold
from sklearn.preprocessing import StandardScaler
from sklearn.svm import _liblinear as lib
from sklearn.metrics import roc_auc_score,average_precision_score
from scipy.special import expit
lib.set_verbosity_wrap(0)
seed=np.random.RandomState(42).randint(2147483647)
def fold(a,b):
 sc=StandardScaler().fit(A[a]);v=y[a].astype(float)
 return sc.transform(A[a]),sc.transform(A[b]),v,np.ones(len(a)),[np.array([],float),len(a)/(2*np.bincount(y[a]))],y[b]==1
A=X[era].values
splits=[];records=[]
for j,(a,b) in enumerate(RepeatedStratifiedKFold(n_splits=5,n_repeats=10,random_state=42).split(A,y)):
 inner=[]
 for k,(i,h) in enumerate(StratifiedKFold(3,shuffle=True,random_state=43+j).split(A[a],y[a])):
  inner.append(fold(a[i],a[h]));records.append([j,k,','.join(X.index[a[i]]),','.join(X.index[a[h]]),','.join(X.index[b])])
 splits.append((inner,fold(a,b),b))
save(pd.DataFrame(records,columns=['outer','inner','train','validation','test']),'folds')
def fit(f,g,choices):
 x,t,v,w,weights,pos=f;x=np.ascontiguousarray(x[:,g]);t=t[:,g];scores=[]
 for i in choices:
  coef,n=lib.train_wrap(x,v,False,0,1e-4,1.,[.1,1.,10.][i//2],weights[i%2],5000,seed,.1,w)
  assert max(n)<5000
  z=t@coef[0,:-1]+coef[0,-1]
  if len(choices)==1:return expit(z)
  diff=z[pos,None]-z[~pos];scores.append(((diff>0).sum()+.5*(diff==0).sum())/diff.size)
 return scores
def run(g):
 p=np.zeros(35)
 for inner,f,b in splits:
  best=np.argmax(np.mean([fit(i,g,range(6)) for i in inner],0))
  p[b]+=fit(f,g,[best])/10
 return p
rng=np.random.default_rng(20261218);rows=[]
for j in range(1001):
 g=[era.index(x) for x in genes] if not j else rng.choice(len(era),21,False)
 p=run(g)
 if j==0:save(pd.DataFrame(dict(sample=X.index,y=y,p=p)),'oof')
 rows.append([j,roc_auc_score(y,p),average_precision_score(y,p),np.mean((p-y)**2),','.join(np.array(era)[g])])
 if j%100==0:print(j,rows[-1][:4],flush=True)
save(pd.DataFrame(rows,columns=['panel','AUC','AP','Brier','genes']),'ml')
