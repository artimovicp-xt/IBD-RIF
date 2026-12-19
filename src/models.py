# IBD-associated transcription and endometrial receptivity
# Original author: Peter Artimovič
# SPDX-License-Identifier: GPL-3.0-only

from panel import *
from sklearn.ensemble import RandomForestClassifier
from sklearn.svm import SVC
from sklearn.pipeline import Pipeline
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import RepeatedStratifiedKFold,StratifiedKFold,RandomizedSearchCV,GridSearchCV
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score,average_precision_score,brier_score_loss
import warnings,json
warnings.filterwarnings('ignore',category=FutureWarning)
SEED=42
def model_specs():
    lr = Pipeline(
        [
            ("scale", StandardScaler()),
            (
                "model",
                LogisticRegression(
                    solver="liblinear", max_iter=5000, random_state=SEED
                ),
            ),
        ]
    )
    lr_grid = {
        "model__C": [0.1, 1.0, 10.0],
        "model__penalty": ["l2"],
        "model__class_weight": [None, "balanced"],
    }

    svm = Pipeline(
        [
            ("scale", StandardScaler()),
            (
                "model",
                SVC(
                    kernel="rbf",
                    probability=True,
                    random_state=SEED,
                ),
            ),
        ]
    )
    svm_grid = {
        "model__C": [0.1, 1.0, 10.0],
        "model__gamma": ["scale", 0.1],
        "model__class_weight": [None, "balanced"],
    }

    rf = RandomForestClassifier(random_state=SEED, n_jobs=1)
    rf_space = {
        "n_estimators": [100, 200],
        "max_depth": [None, 2, 3, 4, 5],
        "min_samples_split": [2, 4, 6],
        "min_samples_leaf": [1, 2, 3, 4],
        "max_features": ["sqrt", 0.5, 1.0],
        "class_weight": [None, "balanced"],
    }
    return {
        "Logistic regression": (lr, "grid", lr_grid),
        "SVM (RBF)": (svm, "grid", svm_grid),
        "Random forest": (rf, "random", rf_space),
    }


def make_search(estimator, search_type, params, inner_cv, fold_seed):
    common = dict(
        estimator=estimator,
        scoring="roc_auc",
        cv=inner_cv,
        n_jobs=1,
        refit=True,
        error_score="raise",
        return_train_score=False,
    )
    if search_type == "grid":
        return GridSearchCV(param_grid=params, **common)
    return RandomizedSearchCV(
        param_distributions=params,
        n_iter=4,
        random_state=fold_seed,
        **common,
    )

x=X[genes]
ref=pd.read_table('Analysis/results/repeated_oof_predictions.tsv').set_index('sample_id').loc[x.index]
rows=[];summ=[];pred=ref[['outcome']].copy()
for name,(model,typ,params) in model_specs().items():
 if name=='Logistic regression':continue
 p=np.zeros((10,len(y)))
 for j,(a,b) in enumerate(RepeatedStratifiedKFold(n_splits=5,n_repeats=10,random_state=42).split(x,y)):
  seed=43+j
  fit=make_search(model,typ,params,StratifiedKFold(3,shuffle=True,random_state=seed),seed).fit(x.iloc[a],y[a])
  p[j//5,b]=fit.predict_proba(x.iloc[b])[:,1]
  rows.append([name,j,fit.best_score_,json.dumps(fit.best_params_,sort_keys=True)])
 v=p.mean(axis=0);pred[name]=v
 delta=abs(v-ref[name]).max()
 summ.append([name,roc_auc_score(y,v),average_precision_score(y,v),brier_score_loss(y,v),delta])
 print(summ[-1],flush=True)
 save(pd.DataFrame(summ,columns=['model','AUC','AP','Brier','max_OOF_delta']),'models')
 save(pred.reset_index(),'model_predictions')
 save(pd.DataFrame(rows,columns=['model','fold','score','parameters']),'model_fits')
