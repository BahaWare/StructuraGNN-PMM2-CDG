#!/usr/bin/env python3
"""Build a traceable PMM2 rescue table and externally audit prioritization scores.

The response data are transcribed from Yuste-Checa et al. (2017), Table 4.
This is a four-variant pilot validation, not a trainable clinical-response dataset.
"""
import itertools
import json
import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from importlib.util import module_from_spec, spec_from_file_location

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, "data")
RES = os.path.join(BASE, "results")
os.makedirs(RES, exist_ok=True)

DOI = "10.1002/humu.23138"
SOURCE = "Yuste-Checa et al. 2017 Table 4"

BASELINE = {
    "p.D65Y": (27.9, 1.8), "p.P113L": (19.0, 8.0),
    "p.R162W": (13.3, 2.8), "p.T237M": (53.4, 8.6),
}

# intervention, concentration_uM, activity values (percent of WT), SD, significance
CONDITIONS = [
    ("compound_IV", 0.1, {"p.D65Y": (38.6, 8.1, "p<0.05"), "p.P113L": (24.9, 1.3, "p<0.001"), "p.R162W": (17.4, 2.8, "p<0.01"), "p.T237M": (67.4, 6.8, "p<0.01")}),
    ("compound_VI", 20.0, {"p.D65Y": (58.0, 17.4, "p<0.01"), "p.P113L": (21.3, 6.3, "ns"), "p.R162W": (18.5, 3.9, "p<0.05"), "p.T237M": (79.2, 16.9, "p<0.01")}),
    ("compound_VII", 20.0, {"p.D65Y": (41.1, 12.1, "p<0.01"), "p.P113L": (29.8, 6.5, "p<0.01"), "p.R162W": (18.6, 2.2, "p<0.01"), "p.T237M": (75.0, 16.4, "p<0.01")}),
    ("compound_VIII", 2.0, {"p.D65Y": (36.8, 5.0, "p<0.001"), "p.P113L": (32.5, 12.2, "p<0.05"), "p.R162W": (16.2, 0.8, "p<0.05"), "p.T237M": (69.9, 8.0, "p<0.01")}),
    ("compound_VIII", 10.0, {"p.D65Y": (27.9, 4.2, "ns"), "p.P113L": (28.9, 4.9, "p<0.001"), "p.R162W": (19.1, 3.0, "p<0.01"), "p.T237M": (83.8, 12.3, "p<0.05")}),
]


def exact_spearman(x, y):
    """Spearman rho and exact two-sided permutation p-value for n=4."""
    # Convert to positional arrays so pandas cannot align biological labels.
    xs, ys = pd.Series(list(x), dtype=float), pd.Series(list(y), dtype=float)
    observed = float(xs.corr(ys, method="spearman"))
    null = [float(xs.corr(pd.Series(p, dtype=float), method="spearman")) for p in itertools.permutations(ys.tolist())]
    pvalue = sum(abs(v) >= abs(observed) - 1e-12 for v in null) / len(null)
    return observed, pvalue


def load_legacy_score_module():
    path = os.path.join(BASE, "scripts", "06_rescuability_map.py")
    spec = spec_from_file_location("rescue_score", path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def main():
    rows = []
    for variant, (baseline, baseline_sd) in BASELINE.items():
        for compound, dose, values in CONDITIONS:
            activity, sd, significance = values[variant]
            rows.append({
                "variant": variant, "intervention": compound, "concentration_uM": dose,
                "baseline_activity_pct_wt": baseline, "baseline_sd": baseline_sd,
                "treated_activity_pct_wt": activity, "treated_sd": sd,
                "absolute_gain_pct_wt": round(activity - baseline, 3),
                "relative_gain": round((activity - baseline) / baseline, 6),
                "reported_significance": significance, "assay": "patient-derived fibroblast cellular model",
                "source": SOURCE, "source_doi": DOI, "source_table": "Table 4", "source_page": 166,
            })
    evidence = pd.DataFrame(rows)
    evidence.to_csv(os.path.join(DATA, "pmm2_rescue_evidence_2017.csv"), index=False)

    features = pd.read_csv(os.path.join(DATA, "pmm2_verified_2025_with_features.csv"))
    cohort = features[features.variant.isin(BASELINE)].copy().set_index("variant")
    agg = evidence.groupby("variant").agg(
        mean_relative_gain=("relative_gain", "mean"),
        max_relative_gain=("relative_gain", "max"),
        significant_conditions=("reported_significance", lambda s: int((s != "ns").sum())),
    )
    audit = cohort.join(agg)

    legacy = load_legacy_score_module()
    audit["existing_hypothesis_score"] = [legacy.rescuability_score(
        legacy.norm_mech(r.mechanism_expert), r.rsa, r.conservation, r.isasa, r.grantham
    ) for _, r in audit.iterrows()]

    # Outcome-blind structural composite. This is explicitly exploratory because it
    # was specified after locating the external study and must be prospectively tested.
    max_disp = float(features.displacement.max())
    audit["exploratory_multifeature_score"] = (
        (1 - audit.rsa) * 0.35 + audit.conservation * 0.20
        + np.minimum(audit.isasa / 50.0, 1.0) * 0.20
        + (audit.displacement / max_disp) * 0.25
    )
    rho_existing, p_existing = exact_spearman(audit.existing_hypothesis_score, audit.mean_relative_gain)
    rho_multi, p_multi = exact_spearman(audit.exploratory_multifeature_score, audit.mean_relative_gain)
    audit.reset_index().to_csv(os.path.join(RES, "external_rescue_variant_audit.csv"), index=False)

    summary = {
        "source": SOURCE, "source_doi": DOI, "n_variants": 4, "n_treated_conditions": 20,
        "endpoint": "mean relative activity gain across five reported compound-dose conditions",
        "existing_score_spearman_rho": round(rho_existing, 3),
        "existing_score_exact_p": round(p_existing, 4),
        "exploratory_multifeature_spearman_rho": round(rho_multi, 3),
        "exploratory_multifeature_exact_p": round(p_multi, 4),
        "status": "pilot_external_validation_underpowered",
        "interpretation": "Directionally suggestive only; n=4 cannot establish predictive validity.",
    }
    with open(os.path.join(RES, "external_rescue_validation_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))
    order = list(BASELINE)
    x = np.arange(len(order)); width = 0.15
    for i, (name, dose, _) in enumerate(CONDITIONS):
        sub = evidence[(evidence.intervention == name) & (evidence.concentration_uM == dose)].set_index("variant")
        axes[0].bar(x + (i-2)*width, sub.loc[order].relative_gain * 100, width, label=f"{name.replace('compound_','C')} {dose:g} uM")
    axes[0].axhline(0, color="black", lw=0.8); axes[0].set_xticks(x, order)
    axes[0].set_ylabel("Activity gain vs baseline (%)"); axes[0].set_title("Published cellular rescue responses")
    axes[0].legend(fontsize=7, ncol=2)
    axes[1].scatter(audit.exploratory_multifeature_score, audit.mean_relative_gain * 100, s=65, color="#176b87")
    for variant, r in audit.iterrows(): axes[1].annotate(variant, (r.exploratory_multifeature_score, r.mean_relative_gain*100), xytext=(4,4), textcoords="offset points", fontsize=8)
    axes[1].set_xlabel("Exploratory multi-feature score"); axes[1].set_ylabel("Mean activity gain (%)")
    axes[1].set_title(f"Pilot external association: rho={rho_multi:.2f}, exact p={p_multi:.3f}, n=4")
    fig.suptitle("PMM2 rescue evidence audit - not a clinical-response model", fontweight="bold")
    fig.tight_layout(); fig.savefig(os.path.join(RES, "external_rescue_validation.png"), dpi=180); plt.close(fig)

    report = f"""# External Rescue Evidence Audit

## Result

Yuste-Checa et al. (2017) Table 4 provides 20 treated observations across four independent PMM2 variants. The existing hypothesis score showed Spearman rho = **{rho_existing:.2f}** (exact p = **{p_existing:.3f}**) against mean relative activity gain. An exploratory structure/conservation/interface/flexibility composite showed rho = **{rho_multi:.2f}** (exact p = **{p_multi:.3f}**).

## Interpretation boundary

The direction is suggestive, but **n=4 is too small to claim predictive validity**. All weights in the exploratory composite are frozen here for a future independent test; they must not be optimized on these four variants. The interventions are candidate pharmacological chaperones from one cellular-model study, not clinical treatments.

## Traceability

- Source: Yuste-Checa et al., *Human Mutation* 2017, DOI `{DOI}`.
- Values: Table 4, page 166; means and SDs from at least three independent experiments.
- Dataset: `data/pmm2_rescue_evidence_2017.csv`.
"""
    with open(os.path.join(RES, "external_rescue_validation_report.md"), "w", encoding="utf-8") as f: f.write(report)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
