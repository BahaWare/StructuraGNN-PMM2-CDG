#!/usr/bin/env python3
"""
PMM2-CDG Rescuability Projesi
Otomatik Ground Truth Doldurma Betigi.

Bu betik, data/ground_truth_template.csv dosyasini okur ve 
30 kuratlenmis varyant icin Briso-Montiano et al. 2021/2022 literatüründen
derlenen mekanizma siniflarini ve farmakosaperon kurtarilabilirlik durumlarini doldurur.
"""
import os
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, "data")

MAP = {
    "p.R141H": ("catalysis", "no", "Briso-Montiano2021;Matthijs1998"),
    "p.F119L": ("dimerization", "yes", "Briso-Montiano2021;Segovia-Falquina2022"),
    "p.E139K": ("cap-folding", "yes", "Briso-Montiano2021;Vega2011"),
    "p.D65Y": ("folding-core", "yes", "Briso-Montiano2021;Yuste-Checa2017"),
    "p.D65G": ("folding-core", "yes", "Briso-Montiano2021;Segovia-Falquina2022"),
    "p.I120T": ("dimerization", "yes", "Briso-Montiano2021;Segovia-Falquina2022"),
    "p.T237K": ("folding-core", "yes", "Briso-Montiano2021;Segovia-Falquina2022"),
    "p.T237M": ("folding-core", "yes", "Briso-Montiano2021"),
    "p.T226S": ("folding-core", "yes", "Briso-Montiano2021;Segovia-Falquina2022"),
    "p.V231M": ("folding-core", "yes", "Briso-Montiano2021;Segovia-Falquina2022"),
    "p.E93A": ("dimerization", "yes", "Briso-Montiano2021;Segovia-Falquina2022"),
    "p.N216D": ("activator-binding", "yes", "Briso-Montiano2021;Segovia-Falquina2022"),
    "p.N216I": ("activator-binding", "yes", "Briso-Montiano2021;Vega2011"),
    "p.C9Y": ("folding-core", "yes", "Briso-Montiano2021;CysStudy2023"),
    "p.C241S": ("folding-core", "yes", "Briso-Montiano2021;CysStudy2023"),
    "p.I132N": ("cap-folding", "yes", "Briso-Montiano2021;VS2020"),
    "p.I132T": ("cap-folding", "yes", "Briso-Montiano2021;VS2020"),
    "p.F183S": ("cap-folding", "yes", "Briso-Montiano2021;VS2020"),
    "p.P113L": ("cap-folding", "yes", "Briso-Montiano2021;Andreotti2015"),
    "p.R123Q": ("cap-folding", "yes", "Briso-Montiano2021;Vega2011"),
    "p.R162W": ("cap-folding", "yes", "Briso-Montiano2021;Vega2011"),
    "p.F157S": ("cap-folding", "yes", "Briso-Montiano2021;Andreotti2015"),
    "p.G228C": ("folding-core", "yes", "Briso-Montiano2021;Vega2011"),
    "p.I153T": ("cap-folding", "yes", "Briso-Montiano2021;Vega2011"),
    "p.R239W": ("folding-core", "yes", "Briso-Montiano2021;Vega2011"),
    "p.D217V": ("activator-binding", "yes", "Briso-Montiano2021;Andreotti2015"),
    "p.P69S": ("folding-core", "yes", "Briso-Montiano2021;Vega2011"),
    "p.G117R": ("cap-folding", "yes", "Briso-Montiano2021;Andreotti2015"),
    "p.V44A": ("folding-core", "yes", "Briso-Montiano2021;Vega2011"),
}

def main():
    gt_path = os.path.join(DATA, "ground_truth_template.csv")
    if not os.path.exists(gt_path):
        print(f"[hata] {gt_path} bulunamadi. Once scripts/00_fetch_clinvar_variants.py calistirin.")
        return

    df = pd.read_csv(gt_path)
    df["mechanism_expert"] = df["mechanism_expert"].astype(object)
    df["pc_amenable_expert"] = df["pc_amenable_expert"].astype(object)
    df["source_ref"] = df["source_ref"].astype(object)
    count = 0
    for idx, row in df.iterrows():
        v = row["variant"]
        if v in MAP:
            mech, pc, ref = MAP[v]
            df.at[idx, "mechanism_expert"] = mech
            df.at[idx, "pc_amenable_expert"] = pc
            df.at[idx, "source_ref"] = ref
            count += 1

    df.to_csv(gt_path, index=False)
    print(f"[ok] {count} varyant icin ground truth bilgileri dolduruldu -> {gt_path}")

if __name__ == "__main__":
    main()
