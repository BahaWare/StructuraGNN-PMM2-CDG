#!/usr/bin/env python3
"""
PMM2-CDG StructuraGNN Projesi
Adim 06: ONCELIKLENDIRME HIPOTEZ SKORU (Prioritization Hypothesis Score) HARITASI.
          (SADECE GERCEK YAPISAL VERI)

NOT: Bu skor, deneysel farmakosaperon yanit verisiyle kalibre edilmemistir.
Temel yapisal parametreler (RSA, konservasyon, iSASA, Grantham) ve mekanizma
sinifindan turetilmis bir on-eleme hipotez skoru olarak sunulmalidir.
Islak laboratuvar dogrulama gerektiren bir tarama onceligi cikarimi yapar.

Girdi (ZORUNLU): data/pmm2_variants_with_features.csv  (adim 02/05 ciktisi)
Cikti: results/rescuability_map.csv, results/rescuability_map.png
"""
import os
import numpy as np
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, "data")
RES = os.path.join(BASE, "results")
os.makedirs(RES, exist_ok=True)

STRATEGY = {
    "folding-core": "Gomuk cekirdek stabilizatoru (allosterik PC)",
    "cap-folding": "Kapak-domain stabilizatoru (PC)",
    "dimerization": "Dimer-arayuzu stabilizatoru (OZGUN ODAK)",
    "activator-binding": "Aktivator-mimetik (G16BP analogu; epalrestat mekanizmasiyla uyumlu)",
    "catalysis": "Kurtarilamaz olabilir (aktif bolge hasari) -> gen/mRNA tedavisi",
    "unknown":   "Mekanizma belirlenemedi -> Manuel inceleme gerekli",
}


def rescuability_score(mech, rsa, conservation, isasa, grantham):
    """Onceliklendirme Hipotez Skoru (0-1). Deneysel veriyle kalibre edilmemistir.
    
    Agirliklar:
      +0.40  mekanizma sinifi (folding/dimerizasyon -> PC adayi)
      +0.25  gomululuk (1 - RSA) -> yapisal kusur vekili
      +0.15  evrimsel konservasyon
      +0.15  dimer arayuzu alani iSASA (dimerization)
      +0.05  biyofiziksel mutasyon siddeti (Grantham)
    
    'unknown' mekanizma -> skor 0.1 (guvensiz tahmin, manuel inceleme)
    """
    # Bilinmeyen mekanizma: dusuk guvenilirlik, el ile incelenmeli
    if mech == "unknown":
        return 0.1

    s = 0.0
    if mech in ("folding-core", "cap-folding", "dimerization"):
        s += 0.4
    elif mech in ("activator-binding",):
        s += 0.2
    # catalysis: s += 0.0 (PC kurtaramaz)

    # 1. Burial depth (proxy for stability defect): (1.0 - RSA) * 0.25
    if rsa is not None and not (isinstance(rsa, float) and np.isnan(rsa)):
        s += (1.0 - float(rsa)) * 0.25

    # 2. Evolutionary Conservation: conservation * 0.15
    if conservation is not None and not (isinstance(conservation, float) and np.isnan(conservation)):
        s += float(conservation) * 0.15

    # 3. Dimerization Interface Area (iSASA): (isasa / 50.0) * 0.15
    if mech == "dimerization" and isasa is not None and not (isinstance(isasa, float) and np.isnan(isasa)):
        s += min(float(isasa) / 50.0, 1.0) * 0.15
    elif mech in ("folding-core", "cap-folding") and isasa is not None and float(isasa) > 5.0:
        s += min(float(isasa) / 50.0, 1.0) * 0.05

    # 4. Biophysical Mutation Severity (Grantham Score): max +0.05
    if grantham is not None and not (isinstance(grantham, float) and np.isnan(grantham)):
        g = float(grantham)
        if g < 150:
            s += (g / 150.0) * 0.05
        else:
            s += max(0.0, (1.0 - (g - 150.0)/150.0) * 0.05)

    return round(min(s, 1.0), 3)


def norm_mech(m):
    """Mekanizma string'ini standart sinif etiketine donustur.
    Tanınmayan degerler 'unknown' olarak siniflandirilir (sessizce folding-core olmaz).
    """
    m = str(m).strip().lower()
    if m in ("", "nan", "none", "unknown"):
        return "unknown"
    if "core" in m:
        return "folding-core"
    if "cap" in m:
        return "cap-folding"
    if "dimer" in m:
        return "dimerization"
    if "activator" in m:
        return "activator-binding"
    if "catal" in m:
        return "catalysis"
    # Tanimlanamayan -> unknown (degerlik sahte artisi onlenir)
    return "unknown"


def main():
    src = os.path.join(DATA, "pmm2_variants_with_features.csv")
    if not os.path.exists(src):
        raise SystemExit(
            "[DURDU] data/pmm2_variants_with_features.csv yok. "
            "Once scripts/02_structural_features.py (ve tercihen 03, 05) calistir. "
            "Sentetik/demo veri KULLANILMAZ."
        )
    df = pd.read_csv(src)
    mech_col = "mechanism_predicted" if "mechanism_predicted" in df.columns else "mechanism_expert_partial"
    df["mechanism"] = df[mech_col].map(norm_mech)

    df["strategy"] = df["mechanism"].map(STRATEGY)
    df["rescuability"] = [rescuability_score(m, r, c, i, g)
                          for m, r, c, i, g in zip(df["mechanism"], df["rsa"], df["conservation"], df["isasa"], df["grantham"])]

    cols = ["variant", "position", "mechanism", "rsa", "conservation", "isasa", "grantham", "displacement", "rescuability", "strategy"]
    out = df[[c for c in cols if c in df.columns]].sort_values("rescuability", ascending=False)
    out.to_csv(os.path.join(RES, "rescuability_map.csv"), index=False)
    print(out.to_string(index=False))

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    colors = {"folding-core": "#d62728", "cap-folding": "#ff7f0e", "dimerization": "#1f77b4",
              "activator-binding": "#2ca02c", "catalysis": "#7f7f7f", "unknown": "#b0b0b0"}
    fig, ax = plt.subplots(figsize=(10, max(4, len(out) * 0.28)))
    yy = list(range(len(out)))
    ax.barh(yy, out["rescuability"], color=[colors.get(m, "gray") for m in out["mechanism"]])
    ax.set_yticks(yy)
    ax.set_yticklabels(out["variant"], fontsize=7)
    ax.invert_yaxis()
    ax.set_xlabel("Onceliklendirme Hipotez Skoru (0-1) [Deneysel kalibre edilmemistir]")
    ax.set_title("PMM2-CDG Varyant Onceliklendirme Hipotez Skoru Haritasi\n"
                 "(Islak lab dogrulamasi olmaksizin klinik tahminde kullanilmaz)")
    ax.legend(handles=[Patch(color=c, label=l) for l, c in colors.items() if l in out['mechanism'].values],
              fontsize=7, loc="lower right")
    plt.tight_layout()
    fig.savefig(os.path.join(RES, "rescuability_map.png"), dpi=150)
    print("\n[ok] Hipotez haritasi -> results/rescuability_map.csv ve results/rescuability_map.png")


if __name__ == "__main__":
    main()
