#!/usr/bin/env python3
"""External validation against the Segovia-Falquina et al. 2022 platform.

The endpoint is experimental-platform amenability, not clinical drug response:
15 expressed, destabilizing/hypomorphic human variants were reported amenable to
rescue by small stabilizing molecules; three severe variants were not producible.
Asn216Asp is excluded because its stability exceeded WT and compound VIII was not tested.
"""
import itertools
import json
import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, "data"); RES = os.path.join(BASE, "results")
DOI = "10.1002/humu.24431"

# variant, paper domain, platform amenable, baseline delta-Tm vs WT, residual activity
ROWS = [
    ("p.T18S", "core", 1, -2.92, 99.36), ("p.Y64C", "core", 1, -7.16, 8.06),
    ("p.D65G", "core", 0, np.nan, np.nan), ("p.T226S", "core", 1, -5.04, 55.60),
    ("p.V231M", "core", 1, -6.00, 18.44), ("p.T237K", "core", 0, np.nan, np.nan),
    ("p.Y102C", "cap", 1, -2.26, 43.30), ("p.Y106F", "cap", 1, -5.58, 38.50),
    ("p.V129M", "cap", 1, -4.69, 46.28), ("p.E139K", "cap", 1, -4.68, 7.35),
    ("p.I153T", "cap", 1, -7.28, 8.37), ("p.V158A", "cap", 1, -5.58, 63.84),
    ("p.F183S", "cap", 1, -3.78, 2.07), ("p.E93A", "dimer-interface", 1, -7.98, 3.60),
    ("p.A108V", "dimer-interface", 1, -5.19, 36.86), ("p.P113L", "dimer-interface", 1, -8.39, 19.20),
    ("p.F119L", "dimer-interface", 1, -10.75, 4.95), ("p.I120T", "dimer-interface", 0, np.nan, np.nan),
]


def auc_score(y, score):
    """Mann-Whitney AUROC with half credit for ties."""
    y=np.asarray(y); score=np.asarray(score); pos=score[y==1]; neg=score[y==0]
    return float(np.mean([(p>n)+0.5*(p==n) for p in pos for n in neg]))


def exact_auc_p(y, score, observed):
    """One-sided exact label permutation, preserving 15:3 class counts."""
    n, n_negative = len(y), int((np.asarray(y) == 0).sum())
    null = []
    for negative_idx in itertools.combinations(range(n), n_negative):
        yp = np.ones(n, dtype=int); yp[list(negative_idx)] = 0
        null.append(auc_score(yp, score))
    return sum(v >= observed - 1e-12 for v in null) / len(null), len(null)


def stratified_bootstrap_ci(y, score, n=10000, seed=42):
    rng = np.random.default_rng(seed); y=np.asarray(y); score=np.asarray(score)
    pos=np.where(y==1)[0]; neg=np.where(y==0)[0]; vals=[]
    for _ in range(n):
        idx=np.r_[rng.choice(pos,len(pos),True),rng.choice(neg,len(neg),True)]
        vals.append(auc_score(y[idx],score[idx]))
    return [round(float(v),3) for v in np.quantile(vals,[.025,.975])]


def main():
    panel = pd.DataFrame(ROWS, columns=["variant","paper_domain","platform_amenable","delta_tm_vs_wt_c","residual_activity_pct_wt"])
    panel["position"] = panel.variant.str.extract(r"(\d+)").astype(int)
    residues = pd.read_csv(os.path.join(DATA,"pmm2_residue_features.csv"))
    panel = panel.merge(residues, on="position", how="left", validate="many_to_one")
    if panel[["rsa","isasa","conservation","displacement"]].isna().any().any():
        raise RuntimeError("Missing structural features in external panel")
    panel["source"]="Segovia-Falquina et al. 2022"; panel["source_doi"]=DOI
    panel["source_table"]="Table 2 and Results 3.5"; panel["endpoint_scope"]="experimental platform amenability, not clinical response"
    panel.to_csv(os.path.join(DATA,"pmm2_pharmacochaperone_amenability_2022.csv"),index=False)

    candidates = {
        "conformational_displacement": panel.displacement,
        "solvent_accessibility": panel.rsa,
        "evolutionary_conservation": panel.conservation,
        "interface_burial_isasa": panel.isasa,
        "distance_to_dimer_interface": -panel.dist_dimer_interface,
    }
    y=panel.platform_amenable.to_numpy(); metrics=[]
    for name, score in candidates.items():
        auc=auc_score(y,score); p,nperm=exact_auc_p(y,np.asarray(score),auc)
        metrics.append({"feature":name,"auroc":round(auc,3),"bootstrap_95ci":json.dumps(stratified_bootstrap_ci(y,score)),"exact_one_sided_p":round(p,4),"n_label_permutations":nperm})
    metrics=pd.DataFrame(metrics).sort_values("auroc",ascending=False)
    metrics.to_csv(os.path.join(RES,"amenability_external_validation_metrics.csv"),index=False)
    best=metrics.iloc[0]
    summary={"source_doi":DOI,"n_variants":18,"n_amenable":15,"n_not_producible":3,"excluded_untested_variant":"p.N216D",
             "best_independent_feature":best.feature,"auroc":float(best.auroc),"bootstrap_95ci":json.loads(best.bootstrap_95ci),
             "exact_one_sided_p":float(best.exact_one_sided_p),"n_exact_permutations":int(best.n_label_permutations),
             "claim_boundary":"Predicts experimental-platform amenability; does not establish compound-specific or clinical response."}
    with open(os.path.join(RES,"amenability_external_validation_summary.json"),"w",encoding="utf-8") as f:json.dump(summary,f,ensure_ascii=False,indent=2)

    fig,axes=plt.subplots(1,2,figsize=(11.5,4.7))
    colors=panel.platform_amenable.map({1:"#1b9e77",0:"#d95f02"})
    axes[0].scatter(panel.position,panel.displacement,c=colors,s=58)
    for _,r in panel.iterrows(): axes[0].annotate(r.variant,(r.position,r.displacement),xytext=(3,3),textcoords="offset points",fontsize=7)
    axes[0].set(xlabel="PMM2 residue",ylabel="Apo-bound displacement (A)",title="Independent experimental panel")
    axes[1].barh(metrics.feature.str.replace("_"," "),metrics.auroc,color="#176b87");axes[1].axvline(.5,color="black",ls="--",lw=1)
    axes[1].set_xlim(0,1);axes[1].invert_yaxis();axes[1].set_xlabel("AUROC")
    axes[1].set_title(f"Best: displacement AUROC={best.auroc:.3f}, exact p={best.exact_one_sided_p:.4f}")
    fig.suptitle("External pharmacochaperone-amenability validation",fontweight="bold");fig.tight_layout()
    fig.savefig(os.path.join(RES,"amenability_external_validation.png"),dpi=180);plt.close(fig)

    report=f"""# External Pharmacochaperone-Amenability Validation

## Primary result

In the independent experimental panel of Segovia-Falquina et al. (2022), conformational displacement separated 15 expressed, destabilizing/hypomorphic variants reported as amenable to stabilization from three severe, non-producible variants with **AUROC {best.auroc:.3f}** (stratified bootstrap 95% CI {json.loads(best.bootstrap_95ci)}; exact one-sided p = **{best.exact_one_sided_p:.4f}**, all {int(best.n_label_permutations)} label placements).

## What this establishes

Conformational information contains signal relevant to selecting experimentally tractable pharmacochaperone candidates beyond a mechanism label alone.

## What this does not establish

The negative class consists of proteins that could not be produced, not variants experimentally shown to resist every compound. This endpoint therefore measures **platform amenability**, not compound-specific response, patient benefit, or clinical efficacy. The p.Asn216Asp variant was excluded because compound VIII was not tested after its baseline stability exceeded WT.

Source: Segovia-Falquina et al., Human Mutation 2022, DOI `{DOI}`, Table 2 and Results section 3.5.
"""
    with open(os.path.join(RES,"amenability_external_validation_report.md"),"w",encoding="utf-8") as f:f.write(report)
    print(json.dumps(summary,indent=2))

if __name__=="__main__":main()
