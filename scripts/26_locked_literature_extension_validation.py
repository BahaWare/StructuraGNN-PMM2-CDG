#!/usr/bin/env python3
"""Locked validation on unseen Briso-Montiano 2022 Figure 5 residues.

This is independent at the variant/residue level, but not fully independent at the
label-generation level because the 2025 training review draws on the same structural
literature framework. No model setting is changed after revealing these labels.
"""
import importlib.util
import json
import os
import re

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import balanced_accuracy_score, confusion_matrix, f1_score

BASE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA=os.path.join(BASE,"data");RES=os.path.join(BASE,"results");SEED=42
FEATURES=["rsa","isasa","dist_activator","dist_mg","dist_dimer_interface","conservation","displacement"]
FOREST_SIZES=[50,100,200,400,800]
GROUPS={
 "linker-2":["G175R","G176V","Q177H","F183S","P184T","D185G","G186R","D188G"],
 "activator-binding":["R123Q","R141H","R141C"],
 "uncertain":["Q37H","S47L","E139K","R162W","M212V","A233T","R239W","C241S"],
 "dimerization":["E93A","N101K","L104V","A108V","P113A","P113L","G117R","G117C","F119L","I120T"],
 "catalysis":["G15A","G15R","G15E","T18S","P20S","R21G","R21W","G208A","D209G","N216S","N216I","D217E"],
 "cap-folding":["Y102C","C103F","Y106C","Y106F","V129L","V129M","P131A","I132N","I132F","I132T","F144L","D148N","E151G","I153T","I153M","F157S","F172V"],
 "folding-core":["T237R","T237M","R238G","R238P","L243P","V52G","G57R","V60L","Y64C","D65Y","V67G","V67M","P69S","Y76C","G79V","C192G","H195R","Y205C","F206L","F206S","F207Y","F207S","G214R","G214S","H218D","H218L","Y229S","V231M","C9Y","F11C","F31L","L32R","Q33P","G42R","V43M","V44A","V44L","K51R","D223N","D223E","T226S","G228R","G228C"],
}


def load_bio():
    path=os.path.join(BASE,"scripts","07_biophysical_features.py")
    spec=importlib.util.spec_from_file_location("bio",path);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
    return m


def parse_variant(short):
    m=re.fullmatch(r"([A-Z])(\d+)([A-Z])",short)
    return m.group(1),int(m.group(2)),m.group(3)


def ensemble_proba(train,test,classes):
    proba=np.zeros((len(test),len(classes)))
    for n in FOREST_SIZES:
        model=RandomForestClassifier(n_estimators=n,max_depth=3,min_samples_leaf=2,
            class_weight="balanced",max_features=.7,random_state=SEED,n_jobs=-1)
        model.fit(train[FEATURES],train.mechanism_expert);raw=model.predict_proba(test[FEATURES])
        for j,c in enumerate(model.classes_):proba[:,np.where(classes==c)[0][0]]+=raw[:,j]
    return proba/len(FOREST_SIZES)


def grouped_bootstrap(y,pred,groups,n=10000):
    rng=np.random.default_rng(SEED);ug=np.unique(groups);vals=[]
    for _ in range(n):
        sample=rng.choice(ug,len(ug),True);idx=np.concatenate([np.flatnonzero(groups==g) for g in sample])
        if len(np.unique(y[idx]))==len(np.unique(y)):vals.append(balanced_accuracy_score(y[idx],pred[idx]))
    return np.quantile(vals,[.025,.975])


def permutation_p(y,pred,n=20000):
    rng=np.random.default_rng(SEED);obs=balanced_accuracy_score(y,pred);null=[]
    for _ in range(n):null.append(balanced_accuracy_score(rng.permutation(y),pred))
    return (1+sum(v>=obs for v in null))/(n+1)


def main():
    bio=load_bio();rows=[]
    for mechanism,variants in GROUPS.items():
        for short in variants:
            wt,pos,mut=parse_variant(short)
            rows.append({"variant":f"p.{short}","wt_aa":wt,"position":pos,"mut_aa":mut,
                         "mechanism_expert":mechanism,"source_doi":"10.1002/jimd.12461",
                         "source_figure":"Figure 5A","evidence_level":"primary_structural_classification"})
    full=pd.DataFrame(rows)
    if len(full)!=101 or full.variant.nunique()!=101:raise RuntimeError("Figure 5 reconstruction must contain 101 unique variants")
    full.to_csv(os.path.join(DATA,"pmm2_briso_2022_figure5_mechanisms.csv"),index=False)

    residues=pd.read_csv(os.path.join(DATA,"pmm2_residue_features.csv"))
    full=full.merge(residues[["position"]+FEATURES],on="position",how="left",validate="many_to_one")
    full["grantham"]=[bio.grantham_distance(a,b) for a,b in zip(full.wt_aa,full.mut_aa)]
    full["charge_delta"]=[bio.get_charge(b)-bio.get_charge(a) for a,b in zip(full.wt_aa,full.mut_aa)]
    full["volume_delta"]=[round(bio.VOLUMES[b]-bio.VOLUMES[a],2) for a,b in zip(full.wt_aa,full.mut_aa)]
    if full[FEATURES].isna().any().any():raise RuntimeError("Missing structural features in Figure 5 set")

    train=pd.read_csv(os.path.join(DATA,"pmm2_verified_2025_with_features.csv"))
    train=train[(train.mechanism_expert!="uncertain")&(train.mechanism_expert!="activator-binding")].reset_index(drop=True)
    train_positions=set(train.position)
    eligible=set(train.mechanism_expert)
    test=full[(~full.position.isin(train_positions))&full.mechanism_expert.isin(eligible)].reset_index(drop=True)
    classes=np.array(sorted(eligible));proba=ensemble_proba(train,test,classes)
    pred=classes[proba.argmax(axis=1)];y=test.mechanism_expert.to_numpy();groups=test.position.to_numpy()
    test["predicted"]=pred;test["confidence"]=proba.max(axis=1);test["correct"]=pred==y
    for j,c in enumerate(classes):test[f"p_{c}"]=proba[:,j]
    test.to_csv(os.path.join(RES,"locked_literature_extension_predictions.csv"),index=False)

    ba=balanced_accuracy_score(y,pred);mf1=f1_score(y,pred,average="macro",zero_division=0);ci=grouped_bootstrap(y,pred,groups);p=permutation_p(y,pred)
    per_class=test.groupby("mechanism_expert").agg(n=("variant","size"),residues=("position","nunique"),recall=("correct","mean"),mean_confidence=("confidence","mean")).reset_index()
    per_class.to_csv(os.path.join(RES,"locked_literature_extension_class_metrics.csv"),index=False)
    summary={"source":"Briso-Montiano et al. 2022 Figure 5A","source_doi":"10.1002/jimd.12461",
             "figure_variants_total":101,"figure_labelled":93,"figure_uncertain":8,
             "locked_test_variants":len(test),"locked_test_residues":int(test.position.nunique()),
             "classes":classes.tolist(),"balanced_accuracy":round(float(ba),3),
             "balanced_accuracy_95ci":[round(float(ci[0]),3),round(float(ci[1]),3)],
             "macro_f1":round(float(mf1),3),"label_permutation_p":round(float(p),5),
             "independence_scope":"Unseen variants and residues; shared structural labeling framework, not independent experiments.",
             "model_locked":"forest-size probability ensemble [50,100,200,400,800], unchanged from prospective panel"}
    with open(os.path.join(RES,"locked_literature_extension_summary.json"),"w",encoding="utf-8") as f:json.dump(summary,f,ensure_ascii=False,indent=2)

    cm=confusion_matrix(y,pred,labels=classes,normalize="true")
    fig,axes=plt.subplots(1,2,figsize=(12,4.8));im=axes[0].imshow(cm,vmin=0,vmax=1,cmap="Blues")
    axes[0].set_xticks(range(len(classes)),classes,rotation=35,ha="right");axes[0].set_yticks(range(len(classes)),classes)
    axes[0].set(xlabel="Predicted",ylabel="Published Figure 5 label",title=f"Locked unseen-residue test: BA={ba:.3f}, macro F1={mf1:.3f}")
    for i in range(len(classes)):
        for j in range(len(classes)):axes[0].text(j,i,f"{cm[i,j]:.2f}",ha="center",va="center",color="white" if cm[i,j]>.55 else "black",fontsize=8)
    axes[1].barh(per_class.mechanism_expert,per_class.recall,color="#176b87");axes[1].set_xlim(0,1);axes[1].invert_yaxis()
    axes[1].set_xlabel("Recall");axes[1].set_title("Performance by mechanism class")
    fig.suptitle("Locked literature-extension validation - no post-reveal tuning",fontweight="bold");fig.tight_layout()
    fig.savefig(os.path.join(RES,"locked_literature_extension_validation.png"),dpi=180);plt.close(fig)

    errors=test[~test.correct][["variant","position","mechanism_expert","predicted","confidence"]]
    with open(os.path.join(RES,"locked_literature_extension_report.md"),"w",encoding="utf-8") as f:
        f.write(f"""# Locked Literature-Extension Validation

The frozen forest-size probability ensemble was applied without tuning to **{len(test)} variants at {test.position.nunique()} residue positions never used in training**. Balanced accuracy was **{ba:.3f}** (95% residue-bootstrap CI {ci[0]:.3f}-{ci[1]:.3f}), macro F1 was **{mf1:.3f}**, and label-permutation p was **{p:.5f}**.

## Independence boundary

This is a genuine unseen-variant and unseen-residue test. It is not a fully independent experimental validation because the 2025 training review and the 2022 extension labels share the same structural-classification literature framework. The result measures generalization to new mapped variants, not agreement with new wet-lab mechanism assays.

## Per-class results

{per_class.to_string(index=False)}

## Errors

{errors.to_string(index=False)}
""")
    print(json.dumps(summary,indent=2));print(per_class.to_string(index=False));print(errors.to_string(index=False))

if __name__=="__main__":main()
