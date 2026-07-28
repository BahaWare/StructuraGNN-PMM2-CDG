#!/usr/bin/env python3
"""Leakage-resistant modeling on the traceable 2025 PMM2 mechanism dataset."""
import json
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.base import clone
from sklearn.calibration import calibration_curve
from sklearn.dummy import DummyClassifier
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, balanced_accuracy_score, f1_score, log_loss
from sklearn.model_selection import StratifiedGroupKFold, cross_val_predict
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA, RES = os.path.join(BASE, "data"), os.path.join(BASE, "results")
SEED = 42
FEATURE_SETS = {
    "sequence": ["conservation", "grantham", "charge_delta", "volume_delta"],
    "structure": ["rsa", "isasa", "dist_activator", "dist_mg", "dist_dimer_interface", "displacement"],
    "full": ["rsa", "isasa", "dist_activator", "dist_mg", "dist_dimer_interface", "displacement",
             "conservation", "grantham", "charge_delta", "volume_delta"],
}


def grouped_bootstrap(y, pred, groups, n=3000):
    rng, vals = np.random.default_rng(SEED), []
    ug = np.unique(groups)
    for _ in range(n):
        sample = rng.choice(ug, len(ug), replace=True)
        idx = np.concatenate([np.flatnonzero(groups == g) for g in sample])
        if len(np.unique(y[idx])) == len(np.unique(y)):
            vals.append(balanced_accuracy_score(y[idx], pred[idx]))
    return np.quantile(vals, [0.025, 0.975])


def grouped_permutation_pvalue(X, y, groups, cv, n=300):
    """Pre-specified structure/logistic test with labels permuted by residue."""
    rng = np.random.default_rng(SEED)
    model = pipe(LogisticRegression(max_iter=4000, class_weight="balanced", random_state=SEED))
    observed_pred = cross_val_predict(model, X, y, groups=groups, cv=cv, method="predict")
    observed = balanced_accuracy_score(y, observed_pred)
    unique_groups = np.unique(groups)
    group_labels = np.array([y[np.flatnonzero(groups == g)[0]] for g in unique_groups])
    null = []
    for _ in range(n):
        shuffled = rng.permutation(group_labels)
        lookup = dict(zip(unique_groups, shuffled))
        permuted_y = np.array([lookup[g] for g in groups])
        pred = cross_val_predict(model, X, permuted_y, groups=groups, cv=cv, method="predict")
        null.append(balanced_accuracy_score(permuted_y, pred))
    pvalue = (1 + sum(v >= observed for v in null)) / (n + 1)
    return observed, float(pvalue), np.asarray(null)


def pipe(model):
    return Pipeline([("impute", SimpleImputer(strategy="median")), ("scale", StandardScaler()), ("model", model)])


def main():
    df = pd.read_csv(os.path.join(DATA, "pmm2_verified_2025_with_features.csv"))
    df = df[df.mechanism_expert != "uncertain"].copy()
    support = df.groupby("mechanism_expert").position.nunique()
    eligible = support[support >= 3].index
    excluded = support[support < 3].index.tolist()
    df = df[df.mechanism_expert.isin(eligible)].reset_index(drop=True)
    y, groups = df.mechanism_expert.to_numpy(), df.position.to_numpy()
    cv = StratifiedGroupKFold(n_splits=3, shuffle=True, random_state=SEED)
    models = {
        "majority": DummyClassifier(strategy="most_frequent"),
        "logistic": LogisticRegression(max_iter=4000, class_weight="balanced", random_state=SEED),
        # Class predictions come directly from the SVM. Confidence diagnostics
        # below use a softmax of out-of-fold decision scores, avoiding the
        # deprecated probability=True path and its non-grouped internal Platt fit.
        "svm_rbf": SVC(C=1.0, kernel="rbf", class_weight="balanced"),
    }
    rows, oof_rows = [], []
    for fs, cols in FEATURE_SETS.items():
        for name, estimator in models.items():
            model = pipe(clone(estimator))
            pred = cross_val_predict(model, df[cols], y, groups=groups, cv=cv, method="predict")
            if name == "svm_rbf":
                decision = cross_val_predict(
                    model, df[cols], y, groups=groups, cv=cv,
                    method="decision_function",
                )
                decision = np.asarray(decision)
                if decision.ndim == 1:
                    decision = np.column_stack([-decision, decision])
                exp_decision = np.exp(decision - decision.max(axis=1, keepdims=True))
                proba = exp_decision / exp_decision.sum(axis=1, keepdims=True)
            else:
                proba = cross_val_predict(
                    model, df[cols], y, groups=groups, cv=cv,
                    method="predict_proba",
                )
            classes = np.unique(y)
            lo, hi = grouped_bootstrap(y, pred, groups)
            confidence = proba.max(axis=1)
            correctness = (pred == y).astype(float)
            ece = sum((mask.sum()/len(y))*abs(correctness[mask].mean()-confidence[mask].mean())
                      for low in np.linspace(0, .8, 5)
                      for mask in [(confidence >= low) & (confidence < low+.2)] if mask.any())
            rows.append({"feature_set":fs,"model":name,"n":len(df),"groups":df.position.nunique(),
                         "classes":len(classes),"accuracy":accuracy_score(y,pred),
                         "balanced_accuracy":balanced_accuracy_score(y,pred),
                         "macro_f1":f1_score(y,pred,average="macro",zero_division=0),
                         "balanced_accuracy_ci_low":lo,"balanced_accuracy_ci_high":hi,
                         "log_loss":log_loss(y,proba,labels=classes),"ece":ece})
            for i in range(len(df)):
                oof_rows.append({"variant":df.at[i,"variant"],"position":int(groups[i]),"actual":y[i],
                                 "predicted":pred[i],"confidence":confidence[i],"feature_set":fs,"model":name})
    metrics = pd.DataFrame(rows)
    metrics.to_csv(os.path.join(RES,"verified_grouped_validation_metrics.csv"),index=False)
    pd.DataFrame(oof_rows).to_csv(os.path.join(RES,"verified_grouped_oof_predictions.csv"),index=False)
    perm_observed, perm_p, null = grouped_permutation_pvalue(df[FEATURE_SETS["structure"]], y, groups, cv)
    pd.DataFrame({"null_balanced_accuracy": null}).to_csv(
        os.path.join(RES, "verified_structure_permutation_null.csv"), index=False)

    plot = metrics[(metrics.model != "majority") & (metrics.feature_set == "full")]
    fig, ax = plt.subplots(figsize=(7,4.5)); x=np.arange(len(plot)); v=plot.balanced_accuracy.to_numpy()
    ax.bar(x,v,color=["#4c78a8","#f58518"]); ax.errorbar(x,v,
        yerr=[v-plot.balanced_accuracy_ci_low.to_numpy(),plot.balanced_accuracy_ci_high.to_numpy()-v],
        fmt="none",ecolor="black",capsize=5); ax.set_xticks(x,plot.model); ax.set_ylim(0,1.05)
    ax.set_ylabel("Balanced accuracy"); ax.set_title("Traceable labels: residue-grouped 3-fold validation")
    fig.tight_layout(); fig.savefig(os.path.join(RES,"verified_model_validation.png"),dpi=180); plt.close(fig)

    best=metrics[metrics.model!="majority"].sort_values(["balanced_accuracy","macro_f1"],ascending=False).iloc[0]
    summary={"source":"Oliveira et al. 2025 Table 1","source_doi":"10.1186/s13023-025-03669-5",
             "n_modeled":len(df),"unique_residues":int(df.position.nunique()),"eligible_classes":eligible.tolist(),
             "excluded_low_support_classes":excluded,"best_model":best.model,"best_feature_set":best.feature_set,
             "balanced_accuracy":round(float(best.balanced_accuracy),3),
             "balanced_accuracy_95ci":[round(float(best.balanced_accuracy_ci_low),3),round(float(best.balanced_accuracy_ci_high),3)],
             "macro_f1":round(float(best.macro_f1),3),"status":"share_with_caveats",
             "prespecified_structure_logistic_balanced_accuracy":round(float(perm_observed),3),
             "prespecified_group_permutation_pvalue":round(float(perm_p),4)}
    with open(os.path.join(RES,"verified_model_summary.json"),"w",encoding="utf-8") as f: json.dump(summary,f,indent=2)
    with open(os.path.join(RES,"verified_model_report.md"),"w",encoding="utf-8") as f:
        f.write(f"""# Verified-label Modeling Report\n\n## Status: Share with caveats\n\n- Source: Oliveira et al. 2025, Table 1, DOI 10.1186/s13023-025-03669-5.\n- Modeled: **{len(df)} variants / {df.position.nunique()} residues / {len(eligible)} classes**.\n- Excluded for low support: **{', '.join(excluded)}**.\n- Best fixed model: **{best.model}** with **{best.feature_set}** features.\n- Balanced accuracy: **{best.balanced_accuracy:.3f}** (95% grouped-bootstrap CI {best.balanced_accuracy_ci_low:.3f}-{best.balanced_accuracy_ci_high:.3f}).\n- Macro F1: **{best.macro_f1:.3f}**.\n- Pre-specified structure/logistic group-permutation p-value: **{perm_p:.4f}** (300 permutations).\n\nThis is residue-grouped internal validation on a traceable secondary structural review. It is not a prospective clinical or pharmacochaperone-response validation.\n""")
    print(json.dumps(summary,indent=2))


if __name__ == "__main__": main()
