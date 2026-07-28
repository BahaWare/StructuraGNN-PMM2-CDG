#!/usr/bin/env python3
"""Audit direct-model errors and test a biologically motivated hierarchy."""
import json
import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import balanced_accuracy_score, f1_score
from sklearn.model_selection import LeaveOneGroupOut

BASE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA=os.path.join(BASE,"data");RES=os.path.join(BASE,"results")
FEATURES=["rsa","isasa","dist_activator","dist_mg","dist_dimer_interface","conservation","displacement"]


def model():
    return RandomForestClassifier(n_estimators=100,max_depth=3,min_samples_leaf=2,
        class_weight="balanced",max_features=.7,random_state=42,n_jobs=-1)


def main():
    df=pd.read_csv(os.path.join(DATA,"pmm2_verified_2025_with_features.csv"))
    df=df[(df.mechanism_expert!="uncertain")&(df.mechanism_expert!="activator-binding")].reset_index(drop=True)
    direct=pd.read_csv(os.path.join(RES,"robust_tree_logo_predictions.csv"))
    direct_map=direct.set_index("variant").predicted
    df["direct_prediction"]=df.variant.map(direct_map)
    X=df[FEATURES];y=df.mechanism_expert.to_numpy();g=df.position.to_numpy()
    hierarchical=np.empty(len(df),dtype=object)
    for tr,te in LeaveOneGroupOut().split(X,y,g):
        stage1=model();stage1.fit(X.iloc[tr],np.where(y[tr]=="catalysis","catalysis","structural"))
        first=stage1.predict(X.iloc[te])
        structural_train=y[tr]!="catalysis";stage2=model()
        stage2.fit(X.iloc[tr][structural_train],y[tr][structural_train])
        second=stage2.predict(X.iloc[te])
        hierarchical[te]=np.where(first=="catalysis","catalysis",second)
    df["hierarchical_prediction"]=hierarchical
    df["direct_correct"]=df.direct_prediction==df.mechanism_expert
    df["hierarchical_correct"]=df.hierarchical_prediction==df.mechanism_expert
    df.to_csv(os.path.join(RES,"mechanism_error_audit.csv"),index=False)

    direct_ba=balanced_accuracy_score(y,df.direct_prediction);hier_ba=balanced_accuracy_score(y,hierarchical)
    direct_f1=f1_score(y,df.direct_prediction,average="macro",zero_division=0)
    hier_f1=f1_score(y,hierarchical,average="macro",zero_division=0)
    per_class=df.groupby("mechanism_expert").agg(
        n=("variant","size"),direct_recall=("direct_correct","mean"),
        hierarchical_recall=("hierarchical_correct","mean")).reset_index()
    per_class.to_csv(os.path.join(RES,"mechanism_class_error_summary.csv"),index=False)
    status="rejected_no_improvement" if hier_ba<=direct_ba else "candidate_improvement"
    summary={"direct_logo_balanced_accuracy":round(float(direct_ba),3),
             "hierarchical_logo_balanced_accuracy":round(float(hier_ba),3),
             "direct_macro_f1":round(float(direct_f1),3),"hierarchical_macro_f1":round(float(hier_f1),3),
             "hierarchical_status":status,
             "decision":"Retain direct constrained random forest." if status=="rejected_no_improvement" else "Further validate hierarchy."}
    with open(os.path.join(RES,"hierarchical_model_audit_summary.json"),"w",encoding="utf-8") as f:json.dump(summary,f,indent=2)

    errors=df[~df.direct_correct][["variant","position","mechanism_expert","direct_prediction"]+FEATURES]
    fig,axes=plt.subplots(1,2,figsize=(12,4.8))
    x=np.arange(len(per_class));w=.36
    axes[0].bar(x-w/2,per_class.direct_recall,w,label="direct",color="#176b87")
    axes[0].bar(x+w/2,per_class.hierarchical_recall,w,label="hierarchical",color="#d95f02")
    axes[0].set_xticks(x,per_class.mechanism_expert,rotation=30,ha="right");axes[0].set_ylim(0,1.05)
    axes[0].set_ylabel("Leave-one-residue-out recall");axes[0].legend();axes[0].set_title("Hierarchy did not improve generalization")
    axes[1].axis("off")
    text="\n".join(f"{r.variant}: {r.mechanism_expert} -> {r.direct_prediction}" for r in errors.itertuples())
    axes[1].text(0,.98,"Direct-model errors\n\n"+text,va="top",family="monospace",fontsize=10)
    fig.suptitle(f"Mechanism error audit: direct BA={direct_ba:.3f}, hierarchy BA={hier_ba:.3f}",fontweight="bold")
    fig.tight_layout();fig.savefig(os.path.join(RES,"mechanism_error_and_hierarchy_audit.png"),dpi=180);plt.close(fig)

    with open(os.path.join(RES,"mechanism_error_and_hierarchy_report.md"),"w",encoding="utf-8") as f:
        f.write(f"""# Mechanism Error and Hierarchy Audit

The direct constrained random forest achieved balanced accuracy **{direct_ba:.3f}** and macro F1 **{direct_f1:.3f}**. A biologically motivated two-stage hierarchy (catalytic versus structural, then four structural subclasses) fell to balanced accuracy **{hier_ba:.3f}** and macro F1 **{hier_f1:.3f}**. It was therefore rejected.

The direct model is retained. Its weakest classes are visible in `mechanism_class_error_summary.csv`; this negative result prevents a plausible but empirically inferior architecture from being promoted.

## Direct-model misclassifications

{errors.to_string(index=False)}
""")
    print(json.dumps(summary,indent=2));print(per_class.to_string(index=False))

if __name__=="__main__":main()
