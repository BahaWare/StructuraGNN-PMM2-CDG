#!/usr/bin/env python3
"""Rigorous, leakage-resistant validation for the PMM2 variant dataset.

The five-class dataset is too sparse for an honest generalisation estimate.
This script therefore separates:
  1) a complete data/provenance audit for all five classes; and
  2) residue-grouped cross-validation for classes with adequate support.

No row from the same residue may appear in both train and test folds.
"""
from __future__ import annotations

import json
import os
from collections import Counter

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.base import clone
from sklearn.dummy import DummyClassifier
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, balanced_accuracy_score, f1_score
from sklearn.model_selection import GroupKFold, cross_val_predict
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, "data")
RES = os.path.join(BASE, "results")
os.makedirs(RES, exist_ok=True)

FEATURE_SETS = {
    "sequence_only": ["conservation", "grantham", "charge_delta", "volume_delta"],
    "structure_only": ["rsa", "isasa", "dist_activator", "dist_mg", "dist_dimer_interface", "displacement"],
    "full": ["rsa", "isasa", "dist_activator", "dist_mg", "dist_dimer_interface",
             "conservation", "grantham", "charge_delta", "volume_delta", "displacement"],
}
MIN_CLASS_ROWS = 5
MIN_CLASS_GROUPS = 5
RANDOM_SEED = 42


def load_labelled() -> pd.DataFrame:
    features = pd.read_csv(os.path.join(DATA, "pmm2_variants_with_features.csv"))
    truth = pd.read_csv(os.path.join(DATA, "ground_truth_template.csv"))
    truth = truth[truth["mechanism_expert"].notna()].copy()
    truth["mechanism_expert"] = truth["mechanism_expert"].astype(str).str.strip()
    truth = truth[truth["mechanism_expert"] != ""]
    merged = features.merge(
        truth[["variant", "mechanism_expert", "source_ref"]], on="variant", how="inner", validate="one_to_one"
    )
    if merged["variant"].duplicated().any():
        raise ValueError("Ground-truth merge produced duplicate variants")
    return merged


def bootstrap_group_ci(y_true, y_pred, groups, metric, n_boot=2000):
    rng = np.random.default_rng(RANDOM_SEED)
    unique_groups = np.unique(groups)
    values = []
    for _ in range(n_boot):
        sampled = rng.choice(unique_groups, size=len(unique_groups), replace=True)
        idx = np.concatenate([np.flatnonzero(groups == g) for g in sampled])
        if len(np.unique(y_true[idx])) < 2:
            continue
        values.append(metric(y_true[idx], y_pred[idx]))
    return float(np.quantile(values, 0.025)), float(np.quantile(values, 0.975))


def pipeline_for(model):
    return Pipeline([
        ("impute", SimpleImputer(strategy="median")),
        ("scale", StandardScaler()),
        ("model", model),
    ])


def main():
    df = load_labelled()
    placeholder_tokens = ("VS2020", "CysStudy2023", "Table?")
    df["provenance_status"] = np.where(
        df["source_ref"].fillna("").map(lambda value: any(token in value for token in placeholder_tokens)),
        "placeholder_reference",
        "citation_present_not_independently_verified",
    )
    audit_rows = []
    for label, part in df.groupby("mechanism_expert", sort=True):
        rows = len(part)
        groups = part["position"].nunique()
        status = "evaluable" if rows >= MIN_CLASS_ROWS and groups >= MIN_CLASS_GROUPS else "insufficient_support"
        audit_rows.append({
            "mechanism": label,
            "labelled_variants": rows,
            "unique_residues": groups,
            "status": status,
            "sources_present": int(part["source_ref"].notna().sum()),
            "placeholder_references": int((part["provenance_status"] == "placeholder_reference").sum()),
        })
    audit = pd.DataFrame(audit_rows)
    audit.to_csv(os.path.join(RES, "ground_truth_audit.csv"), index=False)

    evaluable = audit.loc[audit["status"] == "evaluable", "mechanism"].tolist()
    if len(evaluable) < 2:
        raise SystemExit("At least two classes with adequate residue-level support are required")
    mature = df[df["mechanism_expert"].isin(evaluable)].copy().reset_index(drop=True)
    n_splits = min(5, mature.groupby("mechanism_expert")["position"].nunique().min())
    cv = GroupKFold(n_splits=int(n_splits))
    y = mature["mechanism_expert"].to_numpy()
    groups = mature["position"].to_numpy()

    models = {
        "majority_baseline": DummyClassifier(strategy="most_frequent"),
        "logistic_regression": LogisticRegression(max_iter=3000, class_weight="balanced", random_state=RANDOM_SEED),
    }
    result_rows = []
    prediction_rows = []
    for feature_name, columns in FEATURE_SETS.items():
        X = mature[columns]
        for model_name, estimator in models.items():
            model = pipeline_for(clone(estimator))
            preds = cross_val_predict(model, X, y, groups=groups, cv=cv, method="predict")
            metrics = {
                "accuracy": accuracy_score(y, preds),
                "balanced_accuracy": balanced_accuracy_score(y, preds),
                "macro_f1": f1_score(y, preds, average="macro", zero_division=0),
            }
            ci_low, ci_high = bootstrap_group_ci(
                y, preds, groups, lambda a, b: balanced_accuracy_score(a, b)
            )
            result_rows.append({
                "feature_set": feature_name,
                "model": model_name,
                "n_variants": len(mature),
                "n_residues": mature["position"].nunique(),
                "n_splits": int(n_splits),
                **metrics,
                "balanced_accuracy_ci_low": ci_low,
                "balanced_accuracy_ci_high": ci_high,
            })
            for i, pred in enumerate(preds):
                prediction_rows.append({
                    "variant": mature.at[i, "variant"],
                    "position": int(mature.at[i, "position"]),
                    "actual": y[i],
                    "predicted": pred,
                    "feature_set": feature_name,
                    "model": model_name,
                    "correct": bool(pred == y[i]),
                })

    results = pd.DataFrame(result_rows)
    results.to_csv(os.path.join(RES, "rigorous_validation_metrics.csv"), index=False)
    pd.DataFrame(prediction_rows).to_csv(os.path.join(RES, "grouped_oof_predictions.csv"), index=False)

    plot = results[results["model"] == "logistic_regression"].copy()
    fig, ax = plt.subplots(figsize=(8, 4.8))
    x = np.arange(len(plot))
    values = plot["balanced_accuracy"].to_numpy()
    lower = values - plot["balanced_accuracy_ci_low"].to_numpy()
    upper = plot["balanced_accuracy_ci_high"].to_numpy() - values
    ax.bar(x, values, color=["#4c78a8", "#f58518", "#54a24b"])
    ax.errorbar(x, values, yerr=[lower, upper], fmt="none", ecolor="black", capsize=5)
    ax.axhline(0.5, color="#777", linestyle="--", linewidth=1, label="Binary chance level")
    ax.set_xticks(x, [s.replace("_", "\n") for s in plot["feature_set"]])
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("Residue-grouped balanced accuracy")
    ax.set_title("Ablation analysis with 95% group-bootstrap intervals")
    ax.legend(loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(RES, "rigorous_ablation_validation.png"), dpi=180)
    plt.close(fig)

    best = results[results["model"] == "logistic_regression"].sort_values("balanced_accuracy", ascending=False).iloc[0]
    unsupported = audit[audit["status"] != "evaluable"]["mechanism"].tolist()
    summary = {
        "labelled_variants": int(len(df)),
        "unique_labelled_residues": int(df["position"].nunique()),
        "evaluable_classes": evaluable,
        "unsupported_classes": unsupported,
        "best_feature_set": best["feature_set"],
        "best_balanced_accuracy": round(float(best["balanced_accuracy"]), 4),
        "best_balanced_accuracy_95ci": [round(float(best["balanced_accuracy_ci_low"]), 4),
                                         round(float(best["balanced_accuracy_ci_high"]), 4)],
        "validation_unit": "residue position",
        "claim_scope": "binary discrimination among adequately supported classes only",
        "provenance_status": "not_independently_verified",
        "sharing_status": "needs_revision",
    }
    with open(os.path.join(RES, "rigorous_validation_summary.json"), "w", encoding="utf-8") as handle:
        json.dump(summary, handle, ensure_ascii=False, indent=2)

    report = f"""# Rigorous Validation Report

## Status: Needs revision

- Labelled variants: **{len(df)}** across **{df['position'].nunique()} unique residues**.
- Classes eligible for quantitative validation: **{', '.join(evaluable)}**.
- Classes with insufficient independent residue support: **{', '.join(unsupported)}**.
- Best grouped-CV feature set: **{best['feature_set']}**.
- Balanced accuracy: **{best['balanced_accuracy']:.3f}** (95% residue-bootstrap CI {best['balanced_accuracy_ci_low']:.3f}–{best['balanced_accuracy_ci_high']:.3f}).
- Ground-truth provenance: **not independently verified**; placeholder aliases remain in the source column.

## Methodological safeguards

1. Variants at the same residue are assigned to the same fold.
2. Imputation and scaling are fitted inside each training fold.
3. The result is compared with a majority baseline and feature ablations.
4. Confidence intervals resample residue groups, not individual rows.
5. No five-class generalisation claim is made because three classes lack adequate independent support.

## Blocking issue

The perfect binary separation must not be presented as external validation. The two retained labels are strongly associated with structural regions, and some labels/references are provisional. Every mechanism label must be transcribed from a traceable table or supplement by two independent reviewers before this metric is promoted.

## Required caveat

This analysis estimates discrimination only between adequately represented mechanism classes. It does not validate pharmacochaperone response, clinical benefit, or generalisation to the three under-supported classes. Wet-lab or independent literature-held-out validation remains required.
"""
    with open(os.path.join(RES, "rigorous_validation_report.md"), "w", encoding="utf-8") as handle:
        handle.write(report)
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
