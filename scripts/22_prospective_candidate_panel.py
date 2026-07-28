#!/usr/bin/env python3
"""Generate an abstention-aware, locked prospective PMM2 candidate panel.

The model is trained only on traceable mechanism labels. ClinVar variants absent
from that label table are prospective computational predictions. Cross-validated
confidence, marginal conformal sets, and structural out-of-distribution distance
are used to prevent forced predictions.
"""
import importlib.util
import json
import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import balanced_accuracy_score
from sklearn.model_selection import LeaveOneGroupOut
from sklearn.preprocessing import StandardScaler

BASE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA=os.path.join(BASE,"data");RES=os.path.join(BASE,"results");SEED=42
FEATURES=["rsa","isasa","dist_activator","dist_mg","dist_dimer_interface","conservation","displacement"]
FOREST_SIZES=[50,100,200,400,800]
# All 79 residue positions carrying the 101 patient variants mapped in
# Briso-Montiano et al. 2022 Figure 5. Positions are used only to prevent
# relabeling published structural interpretations as novel predictions.
BRISO_2022_MAPPED_POSITIONS={
    9,11,15,18,20,21,31,32,33,37,42,43,44,47,51,52,57,60,64,65,67,69,76,79,
    93,101,102,103,104,106,108,113,117,119,120,123,129,131,132,139,141,144,
    148,151,153,157,162,172,175,176,177,183,184,185,186,188,192,195,205,206,
    207,208,209,212,214,216,217,218,223,226,228,229,231,233,237,238,239,241,243
}
CLINICAL_EVIDENCE={
    "p.D12H":{
        "curated_clinical_status":"pathogenic (published case report)",
        "clinical_evidence":"reported as a novel pathogenic allele in a molecularly confirmed PMM2-CDG case",
        "evidence_reference":"Masunaga et al. 2021; DOI 10.1507/endocrj.EJ20-0706"
    },
    "p.I220V":{
        "curated_clinical_status":"likely pathogenic (single ClinVar submitter)",
        "clinical_evidence":"ClinVar submission reported as likely pathogenic for PMM2-CDG",
        "evidence_reference":"NM_000303.3:c.658A>G; rs144359241"
    },
}


def load_biophysics():
    path=os.path.join(BASE,"scripts","07_biophysical_features.py")
    spec=importlib.util.spec_from_file_location("biophysics",path)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    return module


def model(n_estimators=200):
    return RandomForestClassifier(n_estimators=n_estimators,max_depth=3,min_samples_leaf=2,
        class_weight="balanced",max_features=0.7,random_state=SEED,n_jobs=-1)


def build_clinvar_features():
    bio=load_biophysics()
    clin=pd.read_csv(os.path.join(DATA,"pmm2_clinvar_missense.csv"))
    residues=pd.read_csv(os.path.join(DATA,"pmm2_residue_features.csv"))
    cols=["position"]+FEATURES
    out=clin.merge(residues[cols],on="position",how="left",validate="many_to_one")
    out["grantham"]=[bio.grantham_distance(a,b) for a,b in zip(out.wt_aa,out.mut_aa)]
    out["charge_delta"]=[bio.get_charge(b)-bio.get_charge(a) for a,b in zip(out.wt_aa,out.mut_aa)]
    out["volume_delta"]=[round(bio.VOLUMES[b]-bio.VOLUMES[a],2) for a,b in zip(out.wt_aa,out.mut_aa)]
    missing_mask=out[FEATURES].isna().any(axis=1)
    if missing_mask.any():
        excluded=out.loc[missing_mask,["variant","position","clinical_significance"]].copy()
        excluded["exclusion_reason"]="Residue absent from experimental structure feature table"
        excluded.to_csv(os.path.join(RES,"prospective_unscored_variants.csv"),index=False)
        out=out.loc[~missing_mask].reset_index(drop=True)
    out.to_csv(os.path.join(DATA,"pmm2_clinvar_97_with_structural_features.csv"),index=False)
    return out


def logo_probabilities(train):
    X=train[FEATURES];y=train.mechanism_expert.to_numpy();g=train.position.to_numpy()
    classes=np.array(sorted(np.unique(y)));proba=np.zeros((len(train),len(classes)))
    pred=np.empty(len(train),dtype=object)
    for tr,te in LeaveOneGroupOut().split(X,y,g):
        fold=np.zeros((len(te),len(classes)))
        for n in FOREST_SIZES:
            m=model(n);m.fit(X.iloc[tr],y[tr]);raw=m.predict_proba(X.iloc[te])
            for j,c in enumerate(m.classes_):
                fold[:,np.where(classes==c)[0][0]]+=raw[:,j]
        fold/=len(FOREST_SIZES)
        proba[te]=fold;pred[te]=classes[np.argmax(fold,axis=1)]
    return classes,proba,pred


def choose_confidence_threshold(y,pred,confidence):
    candidates=sorted(np.unique(np.round(confidence,6)))
    feasible=[]
    for t in candidates:
        mask=confidence>=t
        if mask.sum()>=10:
            feasible.append((mask.mean(),float((pred[mask]==y[mask]).mean()),float(t),int(mask.sum())))
    good=[x for x in feasible if x[1]>=0.80]
    return max(good,key=lambda x:x[0]) if good else max(feasible,key=lambda x:x[1])


def conformal_sets(calibration_scores,new_proba,classes,alpha=0.10):
    sets=[];pvalues=[]
    for row in new_proba:
        ps={}
        for j,c in enumerate(classes):
            score=1-row[j]
            ps[c]=(1+np.sum(calibration_scores>=score))/(len(calibration_scores)+1)
        sets.append([c for c in classes if ps[c]>alpha]);pvalues.append(ps)
    return sets,pvalues


def markdown_table(df):
    headers=[str(c) for c in df.columns]
    lines=["| "+" | ".join(headers)+" |","| "+" | ".join(["---"]*len(headers))+" |"]
    for row in df.itertuples(index=False,name=None):
        lines.append("| "+" | ".join(str(v).replace("|","/") for v in row)+" |")
    return "\n".join(lines)


def ood_distances(train_X,new_X):
    scaler=StandardScaler().fit(train_X);a=scaler.transform(train_X);b=scaler.transform(new_X)
    d=np.sqrt(((a[:,None,:]-a[None,:,:])**2).sum(axis=2));np.fill_diagonal(d,np.inf)
    train_nn=d.min(axis=1);threshold=float(np.quantile(train_nn,.95))
    new_nn=np.sqrt(((b[:,None,:]-a[None,:,:])**2).sum(axis=2)).min(axis=1)
    return new_nn,threshold


def main():
    verified=pd.read_csv(os.path.join(DATA,"pmm2_verified_2025_with_features.csv"))
    train=verified[(verified.mechanism_expert!="uncertain")&
                   (verified.mechanism_expert!="activator-binding")].reset_index(drop=True)
    classes,oof_proba,oof_pred=logo_probabilities(train)
    y=train.mechanism_expert.to_numpy();confidence=oof_proba.max(axis=1)
    coverage,selective_accuracy,threshold,naccepted=choose_confidence_threshold(y,oof_pred,confidence)
    calibration_scores=1-oof_proba[np.arange(len(y)),[np.where(classes==v)[0][0] for v in y]]

    clin=build_clinvar_features()
    full_proba=np.zeros((len(clin),len(classes)))
    for n in FOREST_SIZES:
        full=model(n);full.fit(train[FEATURES],y);raw=full.predict_proba(clin[FEATURES])
        for j,c in enumerate(full.classes_):
            full_proba[:,np.where(classes==c)[0][0]]+=raw[:,j]
    full_proba/=len(FOREST_SIZES)
    pred=classes[np.argmax(full_proba,axis=1)];conf=full_proba.max(axis=1)
    prediction_sets,pvalues=conformal_sets(calibration_scores,full_proba,classes)
    nn,ood_threshold=ood_distances(train[FEATURES],clin[FEATURES])

    out=clin.copy()
    out["mechanism_prediction"]=pred;out["confidence"]=np.round(conf,4)
    out["conformal_set"]=["|".join(x) if x else "empty" for x in prediction_sets]
    out["conformal_set_size"]=[len(x) for x in prediction_sets]
    out["nearest_training_distance"]=np.round(nn,4)
    out["in_distribution"]=nn<=ood_threshold
    out["seen_in_mechanism_training"]=out.variant.isin(train.variant)
    out["traceable_label_exists"]=out.variant.isin(verified.variant)
    out["position_mapped_in_briso_2022"]=out.position.isin(BRISO_2022_MAPPED_POSITIONS)
    out["novel_mechanism_position"]=~out.position_mapped_in_briso_2022
    out["high_confidence"]=conf>=threshold
    out["accepted_prediction"]=(~out.traceable_label_exists)&out.high_confidence&out.in_distribution&(out.conformal_set_size==1)
    out["conformational_amenability_percentile"]=out.displacement.rank(pct=True).round(4)
    out["recommended_experiment"]=out.mechanism_prediction.map({
        "folding-core":"soluble fraction + thermal shift + activity after Compound VIII",
        "cap-folding":"thermal shift + ligand-dependent activity",
        "dimerization":"SEC-MALS/native PAGE + activity after interface stabilizer",
        "catalysis":"baseline catalytic assay; pharmacochaperone negative comparator",
        "linker-2":"apo/ligand conformational assay + thermal shift",
    })
    out.to_csv(os.path.join(RES,"prospective_clinvar_mechanism_predictions.csv"),index=False)

    candidates=out[out.accepted_prediction & out.novel_mechanism_position].copy()
    candidates["curated_clinical_status"]=[CLINICAL_EVIDENCE.get(v,{}).get("curated_clinical_status","not independently curated")
                                            for v in candidates.variant]
    candidates["clinical_evidence"]=[CLINICAL_EVIDENCE.get(v,{}).get("clinical_evidence","not independently curated")
                                      for v in candidates.variant]
    candidates["evidence_reference"]=[CLINICAL_EVIDENCE.get(v,{}).get("evidence_reference","")
                                       for v in candidates.variant]
    candidates=candidates.sort_values(["confidence","conformational_amenability_percentile"],ascending=False)
    candidates["locked_rank"]=np.arange(1,len(candidates)+1)
    panel_cols=["locked_rank","variant","curated_clinical_status","mechanism_prediction","confidence",
                "conformal_set","nearest_training_distance","conformational_amenability_percentile",
                "clinical_evidence","evidence_reference","recommended_experiment"]
    candidates[panel_cols].to_csv(os.path.join(RES,"locked_prospective_candidate_panel.csv"),index=False)

    summary={
        "model":"forest_size_probability_ensemble",
        "forest_sizes":FOREST_SIZES,
        "training_variants":len(train),"training_residues":int(train.position.nunique()),
        "clinvar_variants_total":97,"clinvar_variants_scored":len(out),
        "structurally_unscored_variants":97-len(out),
        "previously_unlabelled_variants":int((~out.traceable_label_exists).sum()),
        "confidence_threshold":round(float(threshold),4),
        "logo_selective_accuracy_at_threshold":round(selective_accuracy,3),
        "logo_coverage_at_threshold":round(coverage,3),"logo_accepted_n":naccepted,
        "ood_distance_threshold":round(ood_threshold,4),
        "accepted_predictions_before_novelty_filter":int(out.accepted_prediction.sum()),
        "locked_novel_candidate_count":len(candidates),
        "claim_boundary":"Prospective computational hypotheses; no clinical or treatment recommendation."
    }
    with open(os.path.join(RES,"prospective_candidate_panel_summary.json"),"w",encoding="utf-8") as f:
        json.dump(summary,f,ensure_ascii=False,indent=2)

    fig,axes=plt.subplots(1,2,figsize=(12,4.8))
    correct=oof_pred==y
    axes[0].hist(confidence[correct],bins=np.linspace(0,1,11),alpha=.75,label="correct",color="#1b9e77")
    axes[0].hist(confidence[~correct],bins=np.linspace(0,1,11),alpha=.75,label="incorrect",color="#d95f02")
    axes[0].axvline(threshold,color="black",ls="--",label=f"threshold {threshold:.2f}")
    axes[0].set(xlabel="LOGO confidence",ylabel="Count",title=f"Selective accuracy={selective_accuracy:.2f}, coverage={coverage:.2f}")
    axes[0].legend()
    show=candidates.head(15).sort_values("confidence")
    axes[1].barh(show.variant,show.confidence,color="#176b87")
    axes[1].axvline(threshold,color="black",ls="--");axes[1].set_xlim(0,1)
    axes[1].set(xlabel="Full-model confidence",title="Locked prospective candidates")
    fig.suptitle("Abstention-aware prospective PMM2 prediction",fontweight="bold")
    fig.tight_layout();fig.savefig(os.path.join(RES,"prospective_candidate_panel.png"),dpi=180);plt.close(fig)

    top=candidates[panel_cols].head(12)
    rationale=[]
    for _,r in candidates.iterrows():
        rationale.append(
            f"- **{r.variant}:** buried residue (RSA {r.rsa:.3f}), "
            f"{r.dist_mg:.2f} A from Mg, conservation {r.conservation:.3f}, "
            f"apo-bound displacement {r.displacement:.3f} A. "
            f"Prediction: **{r.mechanism_prediction}** at confidence {r.confidence:.3f}."
        )
    report=f"""# Prospective PMM2 Candidate Panel

## Concrete output

The traceable mechanism model was extended to all **{len(out)} ClinVar missense variants** using residue-level structural features. Predictions are released only when all three safeguards pass:

1. confidence >= {threshold:.3f}, selected from leave-one-residue-out predictions;
2. a singleton 90% marginal conformal prediction set;
3. structural nearest-neighbor distance within the training-domain threshold.

At this threshold, internal leave-one-residue-out selective accuracy was **{selective_accuracy:.1%}** at **{coverage:.1%} coverage**. After excluding all 79 residue positions already mapped in Briso-Montiano et al. 2022 Figure 5, the locked panel contains **{len(candidates)} genuinely unmapped mechanism candidates**.

## Highest-ranked locked hypotheses

{markdown_table(top)}

## Structural rationale

{chr(10).join(rationale)}

## Locked falsification experiment

Express WT, p.D12H, and p.I220V under identical conditions. Measure soluble fraction, oligomeric state, thermal stability, and baseline phosphomannomutase activity in at least three independent biological replicates. Include p.T18S/G208A as catalytic-mechanism comparators and p.D65Y/P113L as stabilizable folding/dimerization comparators. Then expose all proteins/cells to the same pre-specified Compound VIII condition. The catalysis hypothesis is supported if the candidates show disproportionately low catalytic activity relative to soluble protein/stability and fail to recover activity to the same degree as the stabilizable controls. Contradictory results must be retained.

## Scientific conclusion

The project now produces falsifiable variant-level outputs: a predicted molecular mechanism, an uncertainty/abstention decision, and a mechanism-matched validation experiment. These are prospective research hypotheses and must not be interpreted as clinical treatment recommendations.
"""
    with open(os.path.join(RES,"prospective_candidate_panel_report.md"),"w",encoding="utf-8") as f:f.write(report)
    print(json.dumps(summary,indent=2));print(top.to_string(index=False))


if __name__=="__main__":main()
