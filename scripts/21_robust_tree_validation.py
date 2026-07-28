#!/usr/bin/env python3
"""Robust post-selection validation of a constrained tree ensemble.

The model was selected after an exploratory benchmark. Therefore the primary LOGO
estimate is explicitly reported as post-selection internal validation and requires a
future locked replication; it is not an independent test-set result.
"""
import json
import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import balanced_accuracy_score, confusion_matrix, f1_score
from sklearn.model_selection import LeaveOneGroupOut, StratifiedGroupKFold

BASE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA=os.path.join(BASE,"data");RES=os.path.join(BASE,"results");SEED=42
FEATURES=["rsa","isasa","dist_activator","dist_mg","dist_dimer_interface","conservation","displacement"]


def model(seed=SEED, trees=150):
    return RandomForestClassifier(n_estimators=trees,max_depth=3,min_samples_leaf=2,
        class_weight="balanced",max_features=0.7,random_state=seed,n_jobs=-1)


def logo_predict(X,y,g):
    pred=np.empty(len(y),dtype=object);importance=[]
    for tr,te in LeaveOneGroupOut().split(X,y,g):
        m=model();m.fit(X.iloc[tr],y[tr]);pred[te]=m.predict(X.iloc[te]);importance.append(m.feature_importances_)
    return pred,np.mean(importance,axis=0)


def group_bootstrap(y,pred,g,n=5000):
    rng=np.random.default_rng(SEED);ug=np.unique(g);vals=[]
    for _ in range(n):
        sample=rng.choice(ug,len(ug),True);idx=np.concatenate([np.flatnonzero(g==x) for x in sample])
        if len(np.unique(y[idx]))==len(np.unique(y)):vals.append(balanced_accuracy_score(y[idx],pred[idx]))
    return np.quantile(vals,[.025,.975])


def repeated_group_cv(X,y,g,n=10):
    rows=[]
    for seed in range(n):
        pred=np.empty(len(y),dtype=object);cv=StratifiedGroupKFold(3,shuffle=True,random_state=seed)
        for tr,te in cv.split(X,y,g):
            m=model(seed);m.fit(X.iloc[tr],y[tr]);pred[te]=m.predict(X.iloc[te])
        rows.append({"seed":seed,"balanced_accuracy":balanced_accuracy_score(y,pred),
                     "macro_f1":f1_score(y,pred,average="macro",zero_division=0)})
    return pd.DataFrame(rows)


def grouped_permutation(X,y,g,n=200):
    """Post-selection sensitivity test; residue labels are shuffled as blocks."""
    rng=np.random.default_rng(SEED);cv=StratifiedGroupKFold(3,shuffle=True,random_state=SEED)
    def score(labels):
        p=np.empty(len(labels),dtype=object)
        for tr,te in cv.split(X,labels,g):
            m=model(trees=100);m.fit(X.iloc[tr],labels[tr]);p[te]=m.predict(X.iloc[te])
        return balanced_accuracy_score(labels,p)
    observed=score(y);ug=np.unique(g);gl=np.array([y[np.flatnonzero(g==x)[0]] for x in ug]);null=[]
    for _ in range(n):
        lookup=dict(zip(ug,rng.permutation(gl)));yp=np.array([lookup[x] for x in g]);null.append(score(yp))
    return observed,(1+sum(v>=observed for v in null))/(n+1),np.asarray(null)


def main():
    df=pd.read_csv(os.path.join(DATA,"pmm2_verified_2025_with_features.csv"))
    df=df[(df.mechanism_expert!="uncertain")&(df.mechanism_expert!="activator-binding")].reset_index(drop=True)
    X=df[FEATURES];y=df.mechanism_expert.to_numpy();g=df.position.to_numpy()
    pred,importance=logo_predict(X,y,g);ba=balanced_accuracy_score(y,pred);mf1=f1_score(y,pred,average="macro",zero_division=0)
    ci=group_bootstrap(y,pred,g);repeated=repeated_group_cv(X,y,g);perm_obs,perm_p,null=grouped_permutation(X,y,g)
    oof=df[["variant","position","mechanism_expert"]].copy();oof["predicted"]=pred;oof["correct"]=pred==y
    oof.to_csv(os.path.join(RES,"robust_tree_logo_predictions.csv"),index=False)
    repeated.to_csv(os.path.join(RES,"robust_tree_repeated_group_cv.csv"),index=False)
    pd.DataFrame({"null_balanced_accuracy":null}).to_csv(os.path.join(RES,"robust_tree_permutation_null.csv"),index=False)
    imp=pd.DataFrame({"feature":FEATURES,"mean_logo_importance":importance}).sort_values("mean_logo_importance",ascending=False)
    imp.to_csv(os.path.join(RES,"robust_tree_feature_importance.csv"),index=False)
    summary={"model":"constrained_balanced_random_forest","selection_status":"post_selection_internal_validation",
             "n_variants":len(df),"n_residues":int(df.position.nunique()),"n_classes":int(df.mechanism_expert.nunique()),
             "logo_balanced_accuracy":round(float(ba),3),"logo_balanced_accuracy_95ci":[round(float(ci[0]),3),round(float(ci[1]),3)],
             "logo_macro_f1":round(float(mf1),3),"repeated_group_cv_mean":round(float(repeated.balanced_accuracy.mean()),3),
             "repeated_group_cv_sd":round(float(repeated.balanced_accuracy.std(ddof=0)),3),
             "post_selection_permutation_observed":round(float(perm_obs),3),"post_selection_permutation_p":round(float(perm_p),4),
             "claim_boundary":"Model family was chosen after exploratory benchmarking; future locked replication is required."}
    with open(os.path.join(RES,"robust_tree_validation_summary.json"),"w",encoding="utf-8") as f:json.dump(summary,f,ensure_ascii=False,indent=2)

    labels=sorted(np.unique(y));cm=confusion_matrix(y,pred,labels=labels,normalize="true")
    fig,axes=plt.subplots(1,2,figsize=(12,4.8));im=axes[0].imshow(cm,vmin=0,vmax=1,cmap="Blues")
    axes[0].set_xticks(range(len(labels)),labels,rotation=35,ha="right");axes[0].set_yticks(range(len(labels)),labels)
    axes[0].set(xlabel="Predicted",ylabel="Actual",title=f"Leave-one-residue-out: BA={ba:.3f}, macro F1={mf1:.3f}")
    for i in range(len(labels)):
        for j in range(len(labels)):axes[0].text(j,i,f"{cm[i,j]:.2f}",ha="center",va="center",color="white" if cm[i,j]>.55 else "black",fontsize=8)
    axes[1].barh(imp.feature.str.replace("_"," "),imp.mean_logo_importance,color="#176b87");axes[1].invert_yaxis();axes[1].set_xlabel("Mean fold importance")
    axes[1].set_title(f"Repeated grouped BA={repeated.balanced_accuracy.mean():.3f} +/- {repeated.balanced_accuracy.std(ddof=0):.3f}")
    fig.suptitle("Constrained tree ensemble - post-selection internal validation",fontweight="bold");fig.tight_layout()
    fig.savefig(os.path.join(RES,"robust_tree_validation.png"),dpi=180);plt.close(fig)
    report=f"""# Robust Tree Validation

## Result

A depth-constrained, class-balanced random forest using seven structure/evolution features achieved **{ba:.3f} balanced accuracy** (group-bootstrap 95% CI {ci[0]:.3f}-{ci[1]:.3f}) and **{mf1:.3f} macro F1** under leave-one-residue-out validation. Across ten shuffled residue-grouped 3-fold repetitions, mean balanced accuracy was **{repeated.balanced_accuracy.mean():.3f} +/- {repeated.balanced_accuracy.std(ddof=0):.3f}**. A post-selection grouped permutation sensitivity test gave p={perm_p:.4f}.

## Mandatory interpretation boundary

This model family was selected after an exploratory comparison on the same 35-variant dataset. LOGO prevents residue leakage but does not erase model-selection optimism. The earlier pre-specified logistic result remains the confirmatory test; this result is a stronger **post-selection internal estimate** that must be locked and replicated on newly curated labels.
"""
    with open(os.path.join(RES,"robust_tree_validation_report.md"),"w",encoding="utf-8") as f:f.write(report)
    print(json.dumps(summary,indent=2))

if __name__=="__main__":main()
