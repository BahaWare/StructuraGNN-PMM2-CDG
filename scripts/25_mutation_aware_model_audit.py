#!/usr/bin/env python3
"""Audit mutation-aware features and build a forest-size stability ensemble."""
import json
import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import balanced_accuracy_score, f1_score
from sklearn.model_selection import LeaveOneGroupOut, StratifiedGroupKFold

BASE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA=os.path.join(BASE,"data");RES=os.path.join(BASE,"results");SEED=42
BASE7=["rsa","isasa","dist_activator","dist_mg","dist_dimer_interface","conservation","displacement"]
DELTAS=["grantham","charge_delta","volume_delta"]
FOREST_SIZES=[50,100,200,400,800]


def add_physical_features(df):
    d=df.copy();d["burial"]=1-d.rsa
    d["packing_severity"]=d.burial*abs(d.volume_delta)
    d["clash_risk"]=d.burial*np.maximum(d.volume_delta,0)
    d["cavity_risk"]=d.burial*np.maximum(-d.volume_delta,0)
    d["electrostatic_mg"]=abs(d.charge_delta)/(1+d.dist_mg)
    d["electrostatic_ligand"]=abs(d.charge_delta)/(1+d.dist_activator)
    d["interface_mutation"]=d.isasa*(abs(d.volume_delta)/100+abs(d.charge_delta))
    d["motion_mutation"]=d.displacement*(d.grantham/200)
    d["conserved_severity"]=d.conservation*(d.grantham/200)
    d["mg_severity"]=(d.grantham/200)/(1+d.dist_mg)
    d["ligand_severity"]=(d.grantham/200)/(1+d.dist_activator)
    return d


PHYSICAL=["packing_severity","clash_risk","cavity_risk","electrostatic_mg",
          "electrostatic_ligand","interface_mutation","motion_mutation",
          "conserved_severity","mg_severity","ligand_severity"]


def forest(n=100,seed=SEED):
    return RandomForestClassifier(n_estimators=n,max_depth=3,min_samples_leaf=2,
        class_weight="balanced",max_features=.7,random_state=seed,n_jobs=-1)


def logo_score(df,cols,n=100):
    y=df.mechanism_expert.to_numpy();g=df.position.to_numpy();pred=np.empty(len(y),object)
    for tr,te in LeaveOneGroupOut().split(df[cols],y,g):
        m=forest(n);m.fit(df.iloc[tr][cols],y[tr]);pred[te]=m.predict(df.iloc[te][cols])
    return pred,balanced_accuracy_score(y,pred),f1_score(y,pred,average="macro",zero_division=0)


def stability_logo(df):
    y=df.mechanism_expert.to_numpy();g=df.position.to_numpy();classes=np.array(sorted(np.unique(y)))
    proba=np.zeros((len(y),len(classes)))
    for tr,te in LeaveOneGroupOut().split(df[BASE7],y,g):
        fold=np.zeros((len(te),len(classes)))
        for n in FOREST_SIZES:
            m=forest(n);m.fit(df.iloc[tr][BASE7],y[tr]);raw=m.predict_proba(df.iloc[te][BASE7])
            for j,c in enumerate(m.classes_):fold[:,np.where(classes==c)[0][0]]+=raw[:,j]
        proba[te]=fold/len(FOREST_SIZES)
    pred=classes[proba.argmax(axis=1)]
    return pred,proba,balanced_accuracy_score(y,pred),f1_score(y,pred,average="macro",zero_division=0)


def repeated_stability(df,nseeds=10):
    y=df.mechanism_expert.to_numpy();g=df.position.to_numpy();classes=np.array(sorted(np.unique(y)));rows=[]
    for seed in range(nseeds):
        proba=np.zeros((len(y),len(classes)));cv=StratifiedGroupKFold(3,shuffle=True,random_state=seed)
        for tr,te in cv.split(df[BASE7],y,g):
            fold=np.zeros((len(te),len(classes)))
            for n in FOREST_SIZES:
                m=forest(n,seed);m.fit(df.iloc[tr][BASE7],y[tr]);raw=m.predict_proba(df.iloc[te][BASE7])
                for j,c in enumerate(m.classes_):fold[:,np.where(classes==c)[0][0]]+=raw[:,j]
            proba[te]=fold/len(FOREST_SIZES)
        pred=classes[proba.argmax(axis=1)]
        rows.append({"seed":seed,"balanced_accuracy":balanced_accuracy_score(y,pred),
                     "macro_f1":f1_score(y,pred,average="macro",zero_division=0)})
    return pd.DataFrame(rows)


def main():
    raw=pd.read_csv(os.path.join(DATA,"pmm2_verified_2025_with_features.csv"))
    df=add_physical_features(raw[(raw.mechanism_expert!="uncertain")&
                                 (raw.mechanism_expert!="activator-binding")].reset_index(drop=True))
    sets={"structure_only":BASE7,"mutation_delta_only":DELTAS,
          "structure_plus_delta":BASE7+DELTAS,"mutation_aware_physical":BASE7+PHYSICAL}
    rows=[]
    for name,cols in sets.items():
        _,ba,mf1=logo_score(df,cols)
        rows.append({"feature_set":name,"logo_balanced_accuracy":ba,"logo_macro_f1":mf1})
    comparison=pd.DataFrame(rows).sort_values("logo_balanced_accuracy",ascending=False)
    comparison.to_csv(os.path.join(RES,"mutation_aware_feature_comparison.csv"),index=False)
    pred,proba,ens_ba,ens_f1=stability_logo(df)
    repeated=repeated_stability(df);repeated.to_csv(os.path.join(RES,"forest_stability_repeated_cv.csv"),index=False)
    oof=df[["variant","position","mechanism_expert"]].copy();oof["predicted"]=pred;oof["confidence"]=proba.max(axis=1);oof["correct"]=pred==df.mechanism_expert
    oof.to_csv(os.path.join(RES,"forest_stability_logo_predictions.csv"),index=False)

    clin=add_physical_features(pd.read_csv(os.path.join(DATA,"pmm2_clinvar_97_with_structural_features.csv")))
    profiles=clin[clin.variant.isin(["p.D12H","p.I220V"])][["variant"]+DELTAS+PHYSICAL].copy()
    profiles.to_csv(os.path.join(RES,"locked_candidate_mutation_disruption_profiles.csv"),index=False)
    best_mut=float(comparison.loc[comparison.feature_set!="structure_only","logo_balanced_accuracy"].max())
    summary={"structure_only_logo_ba":round(float(comparison.set_index("feature_set").at["structure_only","logo_balanced_accuracy"]),3),
             "best_mutation_aware_logo_ba":round(best_mut,3),
             "mutation_features_improved_logo":bool(best_mut>comparison.set_index("feature_set").at["structure_only","logo_balanced_accuracy"]),
             "forest_size_stability_ensemble_logo_ba":round(float(ens_ba),3),
             "forest_size_stability_ensemble_macro_f1":round(float(ens_f1),3),
             "repeated_group_cv_mean":round(float(repeated.balanced_accuracy.mean()),3),
             "repeated_group_cv_sd":round(float(repeated.balanced_accuracy.std(ddof=0)),3),
             "selection_status":"post_selection_stability_ensemble",
             "decision":"Retain structural model; mutation-aware terms are candidate-level explanations, not performance-improving classifiers."}
    with open(os.path.join(RES,"mutation_aware_model_audit_summary.json"),"w",encoding="utf-8") as f:json.dump(summary,f,indent=2)

    fig,axes=plt.subplots(1,2,figsize=(12,4.8))
    axes[0].barh(comparison.feature_set.str.replace("_"," "),comparison.logo_balanced_accuracy,color=["#176b87" if x=="structure_only" else "#94a3b8" for x in comparison.feature_set])
    axes[0].axvline(.5,color="black",ls="--");axes[0].set_xlim(0,1);axes[0].invert_yaxis();axes[0].set_xlabel("LOGO balanced accuracy")
    axes[0].set_title("Mutation-aware terms did not improve classification")
    axes[1].plot(repeated.seed,repeated.balanced_accuracy,marker="o",color="#176b87");axes[1].axhline(ens_ba,color="#d95f02",ls="--",label=f"LOGO ensemble {ens_ba:.3f}")
    axes[1].set_ylim(.5,1);axes[1].set(xlabel="Grouped split seed",ylabel="Balanced accuracy",title=f"Repeated mean {repeated.balanced_accuracy.mean():.3f} +/- {repeated.balanced_accuracy.std(ddof=0):.3f}")
    axes[1].legend();fig.suptitle("Mutation-aware feature and forest-stability audit",fontweight="bold");fig.tight_layout()
    fig.savefig(os.path.join(RES,"mutation_aware_model_audit.png"),dpi=180);plt.close(fig)

    with open(os.path.join(RES,"mutation_aware_model_audit_report.md"),"w",encoding="utf-8") as f:
        f.write(f"""# Mutation-aware Model Audit

Mutation identity alone performed poorly, and mutation-aware interaction terms did not improve leave-one-residue-out classification over the seven structural/evolution features. They are retained for candidate-level mechanistic interpretation rather than used to inflate the classifier.

A probability ensemble across forest sizes {FOREST_SIZES} reduced single-size instability and achieved **{ens_ba:.3f} balanced accuracy** and **{ens_f1:.3f} macro F1** under leave-one-residue-out validation. Across ten grouped splits, mean balanced accuracy was **{repeated.balanced_accuracy.mean():.3f} +/- {repeated.balanced_accuracy.std(ddof=0):.3f}**. Because this ensemble was designed after sensitivity analysis, it remains post-selection internal validation.

{comparison.to_string(index=False)}
""")
    print(json.dumps(summary,indent=2));print(comparison.to_string(index=False));print(profiles.to_string(index=False))

if __name__=="__main__":main()
