#!/usr/bin/env python3
"""Build a traceable 41-variant PMM2 mechanism dataset from Oliveira et al. 2025 Table 1.

Source: Orphanet Journal of Rare Diseases 20, 207 (2025)
DOI: 10.1186/s13023-025-03669-5 (CC BY 4.0)
The table was obtained through the NCBI/Europe PMC JATS record PMC12042452.
"""
import importlib.util
import os
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, "data")
RES = os.path.join(BASE, "results")

ROWS = [
    ("C",9,"Y","Folding","core"),("T",18,"S","Catalysis","core"),("R",21,"G","Catalysis","core"),
    ("L",32,"R","Catalysis","core"),("V",44,"A","Folding","core"),("D",65,"Y","Folding","core"),
    ("N",101,"K","Dimerization","cap"),("L",104,"V","Dimerization","cap"),("A",108,"V","Dimerization","cap"),
    ("P",113,"L","Dimerization","cap"),("F",119,"L","Dimerization","cap"),("I",120,"T","Dimerization","cap"),
    ("R",123,"Q","Activator binding","cap"),("V",129,"L","Folding","cap"),("V",129,"M","Folding","cap"),
    ("P",131,"A","Folding","cap"),("I",132,"F","Folding","cap"),("I",132,"T","Folding","cap"),
    ("E",139,"K","Uncertain","cap"),("R",141,"H","Activator binding","cap"),("F",144,"L","Folding","cap"),
    ("D",148,"N","Folding","cap"),("I",153,"T","Folding","cap"),("F",157,"S","Folding","cap"),
    ("R",162,"W","Uncertain","cap"),("F",183,"S","Linker-2","cap"),("G",186,"R","Linker-2","cap"),
    ("D",188,"G","Linker-2","cap"),("F",207,"S","Folding","core"),("G",208,"A","Catalysis","core"),
    ("N",216,"I","Catalysis","core"),("D",223,"N","Folding","core"),("D",223,"E","Folding","core"),
    ("T",226,"S","Folding","core"),("G",228,"C","Folding","core"),("V",231,"M","Folding","core"),
    ("T",237,"R","Folding","core"),("T",237,"M","Folding","core"),("R",238,"P","Folding","core"),
    ("R",239,"W","Uncertain","core"),("C",241,"S","Uncertain","core"),
]


def load_biophysics():
    path = os.path.join(BASE, "scripts", "07_biophysical_features.py")
    spec = importlib.util.spec_from_file_location("biophysics", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def main():
    bio = load_biophysics()
    records = []
    for wt, pos, mut, raw, domain in ROWS:
        label = (("cap-folding" if domain == "cap" else "folding-core") if raw == "Folding" else
                 "activator-binding" if raw == "Activator binding" else
                 raw.lower())
        records.append({
            "variant": f"p.{wt}{pos}{mut}", "wt_aa": wt, "position": pos, "mut_aa": mut,
            "mechanism_expert": label, "mechanism_raw": raw, "domain": domain,
            "evidence_level": "traceable_secondary_structural_review",
            "source_doi": "10.1186/s13023-025-03669-5", "source_table": "Table 1",
            "source_pmc": "PMC12042452",
        })
    verified = pd.DataFrame(records)
    verified.to_csv(os.path.join(DATA, "pmm2_mechanisms_verified_2025.csv"), index=False)

    residues = pd.read_csv(os.path.join(DATA, "pmm2_residue_features.csv"))
    residue_cols = ["position", "rsa", "isasa", "dist_activator", "dist_mg",
                    "dist_dimer_interface", "conservation", "displacement"]
    features = verified.merge(residues[residue_cols], on="position", how="left", validate="many_to_one")
    features["grantham"] = [bio.grantham_distance(a, b) for a, b in zip(features.wt_aa, features.mut_aa)]
    features["charge_delta"] = [bio.get_charge(b)-bio.get_charge(a) for a, b in zip(features.wt_aa, features.mut_aa)]
    features["volume_delta"] = [round(bio.VOLUMES[b]-bio.VOLUMES[a], 2) for a, b in zip(features.wt_aa, features.mut_aa)]
    if features[residue_cols[1:]].isna().any().any():
        raise ValueError("Structural feature join contains missing values")
    features.to_csv(os.path.join(DATA, "pmm2_verified_2025_with_features.csv"), index=False)

    legacy = pd.read_csv(os.path.join(DATA, "ground_truth_template.csv"))
    legacy = legacy[legacy.mechanism_expert.notna()][["variant", "mechanism_expert", "source_ref"]]
    agreement = verified.merge(legacy, on="variant", how="inner", suffixes=("_verified", "_legacy"))
    agreement["agreement"] = agreement.mechanism_expert_verified == agreement.mechanism_expert_legacy
    agreement.to_csv(os.path.join(RES, "ground_truth_source_reconciliation.csv"), index=False)
    print(f"[ok] Verified dataset: {len(verified)} variants; labelled={sum(verified.mechanism_expert!='uncertain')}")
    print(f"[audit] Legacy overlap={len(agreement)}, exact agreement={agreement.agreement.mean():.1%}")
    print(verified.mechanism_expert.value_counts().to_string())


if __name__ == "__main__":
    main()
