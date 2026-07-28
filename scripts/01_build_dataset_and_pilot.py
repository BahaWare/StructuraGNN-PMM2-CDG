#!/usr/bin/env python3
"""
PMM2-CDG Rescuability Projesi
Adim 01: Varyant veri setini kur + pilot betimsel analiz + sekil uret.

Bu betik INTERNET GEREKTIRMEZ. Literaturden derlenmis, elle kuratlenmis
PMM2 patojenik missense varyant listesini kullanir.

Cikti:
  data/pmm2_variants_curated.csv   -> temiz varyant veri seti
  results/pilot_variant_positions.png -> varyantlarin dizideki dagilimi
  results/pilot_summary.txt        -> ozet istatistikler

Kaynaklar (varyant/ozellik anotasyonlari):
  - Briso-Montiano et al. 2021/2022, J Inherit Metab Dis (5 mekanizma sinifi, 101 varyant)
  - Segovia-Falquina et al. 2022, Human Mutation (deneysel stabilite platformu)
  - Yuste-Checa et al. 2017, Human Mutation (farmakosaperon HTS)
  - Andreotti et al. 2015; Vega et al. 2011 (genotip-fenotip)
NOT: Briso-Montiano'nun 93-varyant tam mekanizma tablosu makale ekindedir;
     ground-truth sutunu ('mechanism_expert') o tablodan tamamlanmalidir.
     Asagida yalnizca abstract/metinde ACIKCA gecen anotasyonlar dolduruldu.
"""
import os
import csv

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, "data")
RES = os.path.join(BASE, "results")
os.makedirs(DATA, exist_ok=True)
os.makedirs(RES, exist_ok=True)

# PMM2: UniProt O15305, 246 aa. Cap domain insercu (yaklasik) 96-182 arasi (SAGLAMA GEREKTIRIR,
# gercek pipeline'da yapidan hesaplanacak - burada 'region_provisional' olarak isaretli).
PROTEIN_LEN = 246
CAP_START, CAP_END = 96, 182  # provisional; gercek sinir yapidan dogrulanacak

# --- Kuratlenmis varyant listesi ---
# alanlar: wt, pos, mut, clinical, exp_stability, severity, source, mechanism_expert(TBD/kismi)
variants = [
    # (wt, pos, mut, clinical_significance, experimental_note, severity, source, mechanism_expert)
    ("R", 141, "H", "Pathogenic", "functional null (no homozygote viable)", "severe", "Matthijs1998;Kjaergaard1998", "catalysis/severe"),
    ("F", 119, "L", "Pathogenic", "partial dimer dissociation", "moderate", "Segovia-Falquina2022", "dimerization"),
    ("E", 139, "K", "Pathogenic", "reduced activity", "moderate", "Vega2011", "TBD"),
    ("D", 65, "Y", "Pathogenic", "destabilizing (VS study target)", "moderate", "Yuste-Checa2017;VS2020", "core-folding"),
    ("D", 65, "G", "Pathogenic", "no expression detected", "severe", "Segovia-Falquina2022", "core-folding"),
    ("I", 120, "T", "Pathogenic", "no expression detected; dimerization-region variant", "severe", "Segovia-Falquina2022", "dimerization"),
    ("T", 237, "K", "Pathogenic", "no expression detected", "severe", "Segovia-Falquina2022", "core-folding"),
    ("T", 237, "M", "Pathogenic", "structure solved (7O58/7O5Z); Spanish common", "moderate", "Briso-Montiano2021", "core-folding"),
    ("T", 226, "S", "Pathogenic", "aggregates", "severe", "Segovia-Falquina2022", "core-folding"),
    ("V", 231, "M", "Pathogenic", "aggregates", "severe", "Segovia-Falquina2022", "core-folding"),
    ("E", 93, "A", "Pathogenic", "partial dissociation", "moderate", "Segovia-Falquina2022", "dimerization"),
    ("N", 216, "D", "Pathogenic", "NO thermal destabilization (outlier)", "mild", "Segovia-Falquina2022", "activator/other"),
    ("N", 216, "I", "Pathogenic", "reduced activity", "moderate", "Vega2011", "activator/other"),
    ("C", 9, "Y", "Pathogenic", "aggregation, oxidative-stress sensitive", "severe", "CysStudy2023", "core-folding"),
    ("C", 241, "S", "Pathogenic", "aggregation, oxidative-stress sensitive", "severe", "CysStudy2023", "core-folding"),
    ("I", 132, "N", "Pathogenic", "deleterious/destabilizing (VS study)", "moderate", "VS2020", "TBD"),
    ("I", 132, "T", "Pathogenic", "deleterious/destabilizing (VS study)", "moderate", "VS2020", "TBD"),
    ("F", 183, "S", "Pathogenic", "deleterious/destabilizing (VS study)", "moderate", "VS2020", "cap-folding"),
    ("P", 113, "L", "Pathogenic", "reduced stability", "moderate", "Andreotti2015", "cap-folding"),
    ("R", 123, "Q", "Pathogenic", "reduced activity", "moderate", "Vega2011", "TBD"),
    ("R", 162, "W", "Pathogenic", "reduced activity", "moderate", "Vega2011", "cap-folding"),
    ("F", 157, "S", "Pathogenic", "destabilizing", "moderate", "Andreotti2015", "cap-folding"),
    ("G", 228, "C", "Pathogenic", "reduced activity", "moderate", "Vega2011", "core-folding"),
    ("I", 153, "T", "Pathogenic", "reduced activity", "moderate", "Vega2011", "cap-folding"),
    ("R", 239, "W", "Pathogenic", "reduced activity", "moderate", "Vega2011", "core-folding"),
    ("D", 217, "V", "Pathogenic", "reduced activity", "moderate", "Andreotti2015", "activator/other"),
    ("P", 69, "S", "Pathogenic", "reduced activity", "moderate", "Vega2011", "core-folding"),
    ("G", 117, "R", "Pathogenic", "reduced activity", "moderate", "Andreotti2015", "cap-folding"),
    ("V", 44, "A", "Pathogenic", "reduced activity", "mild", "Vega2011", "core-folding"),
]

fields = ["variant", "wt_aa", "position", "mut_aa", "clinical_significance",
          "experimental_note", "severity", "region_provisional",
          "mechanism_expert_partial", "source"]

rows = []
for wt, pos, mut, clin, note, sev, src, mech in variants:
    region = "cap" if CAP_START <= pos <= CAP_END else "core"
    rows.append({
        "variant": f"p.{wt}{pos}{mut}",
        "wt_aa": wt, "position": pos, "mut_aa": mut,
        "clinical_significance": clin,
        "experimental_note": note,
        "severity": sev,
        "region_provisional": region,
        "mechanism_expert_partial": mech,
        "source": src,
    })

out_csv = os.path.join(DATA, "pmm2_variants_curated.csv")
with open(out_csv, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fields)
    w.writeheader()
    w.writerows(rows)

# --- Pilot ozet ---
from collections import Counter
sev_counts = Counter(r["severity"] for r in rows)
reg_counts = Counter(r["region_provisional"] for r in rows)
mech_counts = Counter(r["mechanism_expert_partial"] for r in rows)

summary = []
summary.append(f"Toplam varyant: {len(rows)}")
summary.append(f"Siddet dagilimi: {dict(sev_counts)}")
summary.append(f"Bolge (provisional) dagilimi: {dict(reg_counts)}")
summary.append(f"Mekanizma (kismi/uzman) dagilimi: {dict(mech_counts)}")
summary.append("")
summary.append("NOT: 'mechanism_expert_partial' yalnizca literaturde acik olan varyantlar icin")
summary.append("dolduruldu. Tam 93-varyant ground-truth Briso-Montiano 2021 ekinden tamamlanacak.")
with open(os.path.join(RES, "pilot_summary.txt"), "w") as f:
    f.write("\n".join(summary))
print("\n".join(summary))

# --- Pilot sekil: varyant pozisyonlari + bolgeler ---
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

fig, ax = plt.subplots(figsize=(11, 3.2))
# domain seritleri
ax.axhspan(0, 1, xmin=0, xmax=1, color="#e8e8e8")
ax.axvspan(CAP_START, CAP_END, color="#ffd9a0", alpha=0.7, label="Cap domain (provisional)")
sev_color = {"severe": "#d62728", "moderate": "#ff7f0e", "mild": "#2ca02c"}
for r in rows:
    ax.plot(r["position"], 0.5, "o", color=sev_color.get(r["severity"], "gray"),
            markersize=8, markeredgecolor="black", markeredgewidth=0.4)
    ax.annotate(r["variant"].replace("p.", ""), (r["position"], 0.5),
                rotation=90, fontsize=6, ha="center", va="bottom", xytext=(0, 6),
                textcoords="offset points")
ax.set_xlim(0, PROTEIN_LEN)
ax.set_ylim(0, 1)
ax.set_yticks([])
ax.set_xlabel("PMM2 rezidu pozisyonu (UniProt O15305, 246 aa)")
ax.set_title("PMM2 patojenik missense varyantlari — pilot harita (siddete gore renk)")
# legend
from matplotlib.lines import Line2D
leg = [Line2D([0], [0], marker="o", color="w", markerfacecolor=c, markersize=8, label=s)
       for s, c in sev_color.items()]
leg.append(Line2D([0], [0], color="#ffd9a0", lw=8, label="Cap domain (prov.)"))
ax.legend(handles=leg, loc="upper right", fontsize=7, ncol=4)
plt.tight_layout()
fig.savefig(os.path.join(RES, "pilot_variant_positions.png"), dpi=150)
print("\nSekil kaydedildi: results/pilot_variant_positions.png")
print("Veri seti kaydedildi: data/pmm2_variants_curated.csv")
