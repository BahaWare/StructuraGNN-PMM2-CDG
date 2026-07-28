#!/usr/bin/env python3
"""Orthogonal audit with the independent Dynamicasome 2025 PMM2 MD catalogue.

The endpoint in Dynamicasome is pathogenicity, not molecular mechanism. Therefore
this analysis does not merge its labels with our mechanism ground truth. Instead,
it asks a deliberately narrower question: can ten published global 10-ns MD
summary features reproduce the five local mechanism classes on the already locked
unseen-residue panel?

The classifier is pre-specified (class-balanced multinomial logistic regression,
C=1) and is not tuned after observing the external-feature result. A weak result
is retained as an informative negative control.
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import balanced_accuracy_score, confusion_matrix, f1_score

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, "data")
RES = os.path.join(BASE, "results")
SEED = 42
SOURCE_DOI = "10.1038/s42003-025-08334-y"
FIGSHARE_DOI = "10.6084/m9.figshare.29132102"
FEATURES = [
    "RG", "SASA", "RMSD", "Tensor of inertia", "Free energy of stability",
    "Contact", "Total H bonds", "Helix", "Beta", "Coil",
]
CLASSES = ["cap-folding", "catalysis", "dimerization", "folding-core", "linker-2"]


def permutation_p(y_true, y_pred, n=20000):
    rng = np.random.default_rng(SEED)
    observed = balanced_accuracy_score(y_true, y_pred)
    null = np.empty(n)
    for i in range(n):
        null[i] = balanced_accuracy_score(rng.permutation(y_true), y_pred)
    return (1 + int(np.sum(null >= observed))) / (n + 1)


def main():
    raw_path = os.path.join(DATA, "pmm2_dynamicasome_2025_raw.csv")
    if not os.path.exists(raw_path):
        raise FileNotFoundError(
            "Missing frozen Dynamicasome table: data/pmm2_dynamicasome_2025_raw.csv"
        )
    raw = pd.read_csv(raw_path)
    if len(raw) != 1454:
        raise RuntimeError(f"Expected 1454 deposited rows, observed {len(raw)}")
    missing = [c for c in ["Mut_aranged", *FEATURES] if c not in raw.columns]
    if missing:
        raise RuntimeError(f"Missing Dynamicasome columns: {missing}")
    if raw[FEATURES].isna().any().any():
        raise RuntimeError("Dynamicasome MD features contain missing values")

    raw["variant"] = "p." + raw["Mut_aranged"].astype(str)
    duplicate_rows = raw[raw["variant"].duplicated(keep=False)].copy()
    unique = raw.drop_duplicates(subset=["variant"], keep="first").copy()
    if len(unique) != 1453 or unique["variant"].nunique() != 1453:
        raise RuntimeError("Expected one exact duplicate and 1453 unique variants")

    canonical = unique[
        ["variant", "Mut_aranged", *FEATURES,
         "HGMD_Clinvar_1_clinvar_call_1_alphaMi", "location"]
    ].copy()
    canonical["source_doi"] = SOURCE_DOI
    canonical["source_repository_doi"] = FIGSHARE_DOI
    canonical.to_csv(
        os.path.join(DATA, "pmm2_dynamicasome_2025_features.csv"), index=False
    )

    train = pd.read_csv(os.path.join(DATA, "pmm2_verified_2025_with_features.csv"))
    train = train[
        (train["mechanism_expert"] != "uncertain")
        & (train["mechanism_expert"] != "activator-binding")
    ].copy()
    locked = pd.read_csv(
        os.path.join(RES, "locked_literature_extension_predictions.csv")
    )
    train_join = train.merge(canonical, on="variant", how="inner", validate="one_to_one")
    test_join = locked.merge(canonical, on="variant", how="inner", validate="one_to_one")
    missing_locked = sorted(set(locked["variant"]) - set(test_join["variant"]))

    if len(train_join) != 35:
        raise RuntimeError("External MD coverage must include all 35 training variants")
    if len(test_join) != 45 or missing_locked != ["p.V43M"]:
        raise RuntimeError(
            f"Unexpected locked-panel MD coverage: n={len(test_join)}, missing={missing_locked}"
        )

    model = LogisticRegression(
        C=1.0, class_weight="balanced", max_iter=5000, solver="lbfgs"
    )
    model.fit(train_join[FEATURES], train_join["mechanism_expert"])
    predicted = model.predict(test_join[FEATURES])
    y = test_join["mechanism_expert"].to_numpy()
    ba = balanced_accuracy_score(y, predicted)
    macro_f1 = f1_score(y, predicted, average="macro", zero_division=0)
    p_value = permutation_p(y, predicted)
    test_join["md_logistic_prediction"] = predicted
    test_join["md_prediction_correct"] = predicted == y
    test_join.to_csv(
        os.path.join(RES, "external_dynamics_mechanism_predictions.csv"), index=False
    )

    candidates = canonical[
        canonical["variant"].isin(["p.D12H", "p.I220V"])
    ].copy()
    candidates.to_csv(
        os.path.join(RES, "locked_candidate_external_dynamics_profiles.csv"),
        index=False,
    )

    summary = {
        "source": "Islam et al. Dynamicasome 2025",
        "source_doi": SOURCE_DOI,
        "source_repository_doi": FIGSHARE_DOI,
        "deposited_rows": int(len(raw)),
        "unique_variants_after_exact_deduplication": int(len(unique)),
        "duplicate_variant": duplicate_rows["variant"].iloc[0],
        "feature_missing_cells": int(raw[FEATURES].isna().sum().sum()),
        "training_coverage": f"{len(train_join)}/{len(train)}",
        "locked_test_coverage": f"{len(test_join)}/{len(locked)}",
        "locked_test_missing_variant": missing_locked,
        "prespecified_model": "class-balanced multinomial logistic regression, C=1",
        "balanced_accuracy": round(float(ba), 3),
        "macro_f1": round(float(macro_f1), 3),
        "label_permutation_p": round(float(p_value), 4),
        "candidate_source_labels": {
            row["variant"]: row["HGMD_Clinvar_1_clinvar_call_1_alphaMi"]
            for _, row in candidates.iterrows()
        },
        "interpretation": (
            "Published global 10-ns MD summaries do not reproduce the five local "
            "mechanism classes on unseen residues. This is an orthogonal negative "
            "control, not evidence against their pathogenicity utility."
        ),
        "claim_boundary": (
            "Dynamicasome predicts pathogenicity; this secondary audit tests "
            "mechanism-class transfer only and must not be presented as an "
            "independent wet-lab validation."
        ),
    }
    with open(
        os.path.join(RES, "external_dynamics_triangulation_summary.json"),
        "w", encoding="utf-8",
    ) as handle:
        json.dump(summary, handle, ensure_ascii=False, indent=2)

    cm = confusion_matrix(y, predicted, labels=CLASSES, normalize="true")
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    axes[0].imshow(cm, vmin=0, vmax=1, cmap="Oranges")
    axes[0].set_xticks(range(len(CLASSES)), CLASSES, rotation=35, ha="right")
    axes[0].set_yticks(range(len(CLASSES)), CLASSES)
    axes[0].set_xlabel("External-MD logistic prediction")
    axes[0].set_ylabel("Published mechanism label")
    axes[0].set_title(f"Orthogonal negative control: BA={ba:.3f}")
    for i in range(len(CLASSES)):
        for j in range(len(CLASSES)):
            axes[0].text(
                j, i, f"{cm[i, j]:.2f}", ha="center", va="center",
                color="white" if cm[i, j] > 0.55 else "black", fontsize=8,
            )

    candidate_matrix = candidates.set_index("variant")[FEATURES]
    axes[1].imshow(candidate_matrix, aspect="auto", cmap="coolwarm", vmin=-2.5, vmax=2.5)
    axes[1].set_yticks(range(len(candidate_matrix)), candidate_matrix.index)
    axes[1].set_xticks(
        range(len(FEATURES)),
        ["RG", "SASA", "RMSD", "Inertia", "Stability", "Contact", "H-bonds",
         "Helix", "Beta", "Coil"],
        rotation=40, ha="right",
    )
    axes[1].set_title("Locked candidates in external MD feature space")
    fig.suptitle(
        "Independent feature-source triangulation (Dynamicasome 2025)",
        fontweight="bold",
    )
    fig.tight_layout()
    fig.savefig(
        os.path.join(RES, "external_dynamics_triangulation.png"), dpi=180
    )
    plt.close(fig)

    with open(
        os.path.join(RES, "external_dynamics_triangulation_report.md"),
        "w", encoding="utf-8",
    ) as handle:
        handle.write(f"""# External Dynamics Triangulation

## Result

The frozen Dynamicasome deposit contained **1,454 rows and 1,453 unique
variants**; `p.A108E` was duplicated exactly. All ten MD feature columns were
complete. Coverage was **35/35 training variants** and **45/46 locked
unseen-residue variants** (`p.V43M` was absent).

Without hyperparameter search, a class-balanced multinomial logistic model
trained on the 35 mechanism-labelled variants achieved **{ba:.3f} balanced
accuracy** and **{macro_f1:.3f} macro F1** on the external-feature locked panel
(one-sided label-permutation p={p_value:.4f}).

## Interpretation

This negative result is retained. Ten global summaries from 10-ns simulations
do not encode the five local mechanism classes well enough to transfer across
unseen residues. It supports keeping local structural geometry as the primary
mechanism representation and prevents an unsupported claim that adding MD
features automatically improves the model.

Both locked candidates (`p.D12H`, `p.I220V`) are labelled `Unknown` in the
deposited source table, so the catalogue does not independently resolve their
clinical status.

## Scope boundary

Dynamicasome was designed for pathogenicity prediction. This audit tests
mechanism-class transfer only; it is not an independent experiment and does not
invalidate the catalogue's stated pathogenicity endpoint.
""")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
