#!/usr/bin/env python3
"""
PMM2-CDG Rescuability Projesi
Adım 12: İleri Seviye Görsel Analizler (Radar Grafiği, Kovaryans Haritası, 2D Etkileşim Ağı).

Bu betik:
  1. p.F119L, p.R141H, p.D65Y, p.N216D varyantlarının biyofiziksel parmak izlerini 
     gösteren çok boyutlu bir RADAR grafiği (variant_radar_profiles.png) çizer.
  2. Tüm 242 rezidü seviyesindeki yapısal özniteliklerin (RSA, konservasyon, deplasman, 
     iSASA, ligand mesafeleri) kovaryans ısı haritasını (residue_feature_correlation.png) çizer.
  3. Dimer arayüzündeki Chain A - Chain B arasındaki kimyasal etkileşimleri 2 boyutlu 
     bir bağlantı ağı şeması (dimer_interaction_network.png) olarak görselleştirir.
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from Bio.PDB import PDBParser

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, "data")
RES = os.path.join(BASE, "results")
STRUCT = os.path.join(BASE, "structures")
os.makedirs(RES, exist_ok=True)

# ----------------- 1. RADAR CHART (SPIDER PLOT) -----------------
def draw_radar_chart():
    print("[..] Radar Grafikleri çiziliyor...")
    feat_path = os.path.join(DATA, "pmm2_variants_with_features.csv")
    if not os.path.exists(feat_path):
        return
    df = pd.read_csv(feat_path)
    
    # Hedef varyantları seç
    targets = ["p.F119L", "p.R141H", "p.D65Y", "p.N216D"]
    df_targets = df[df["variant"].isin(targets)].copy()
    
    if len(df_targets) < len(targets):
        print("[uyari] Bazı hedef varyantlar eksik, radar grafiği çizilemedi.")
        return
        
    categories = ['1 - RSA\n(Gömlük)', 'Evrimsel\nKonservasyon', 'Arayüz\niSASA', 'Grantham\n(Kimyasal)', 'Apo/Bound\nEsneklik', 'Dimer\nYakınlığı']
    N = len(categories)
    
    # Özellikleri 0-1 aralığında normalize et
    profiles = {}
    for _, r in df_targets.iterrows():
        # Dimer yakınlığı: 1 - (dist / max_dist)
        dist_dimer = float(r.get("dist_dimer_interface", 30.0))
        dimer_proximity = max(0.0, 1.0 - (dist_dimer / 30.0))
        
        # Grantham normalize: grantham / 200
        grantham_norm = min(float(r.get("grantham", 0.0)) / 200.0, 1.0)
        
        # iSASA normalize: isasa / 50
        isasa_norm = min(float(r.get("isasa", 0.0)) / 50.0, 1.0)
        
        # Deplasman normalize: displacement / 1.0
        disp_norm = min(float(r.get("displacement", 0.0)) / 1.0, 1.0)
        
        vals = [
            1.0 - float(r.get("rsa", 1.0)),
            float(r.get("conservation", 0.5)),
            isasa_norm,
            grantham_norm,
            disp_norm,
            dimer_proximity
        ]
        # Polar grafiği kapatmak için ilk değeri sona ekle
        vals += vals[:1]
        profiles[r["variant"]] = vals
        
    angles = [n / float(N) * 2 * np.pi for n in range(N)]
    angles += angles[:1]
    
    fig, ax = plt.subplots(figsize=(7, 7), subplot_kw=dict(polar=True))
    
    # Eksenleri çiz
    plt.xticks(angles[:-1], categories, fontsize=9, color="#475569")
    ax.set_rlabel_position(0)
    plt.yticks([0.2, 0.4, 0.6, 0.8, 1.0], ["0.2", "0.4", "0.6", "0.8", "1.0"], color="#94a3b8", size=8)
    plt.ylim(0, 1.1)
    
    # Her varyant için çizgi ve tarama yap
    colors = {"p.F119L": "#3b82f6", "p.R141H": "#ef4444", "p.D65Y": "#f59e0b", "p.N216D": "#10b981"}
    
    for var, vals in profiles.items():
        ax.plot(angles, vals, linewidth=2, linestyle='solid', label=var, color=colors[var])
        ax.fill(angles, vals, colors[var], alpha=0.1)
        
    plt.legend(loc='upper right', bbox_to_anchor=(1.15, 1.15), fontsize=9)
    plt.title("PMM2 Kritik Varyant Biyofiziksel Parmak İzleri (Radar Plot)", fontsize=11, weight='bold', pad=25)
    plt.tight_layout()
    fig.savefig(os.path.join(RES, "variant_radar_profiles.png"), dpi=150)
    print("[ok] Varyant radar grafikleri çizildi -> results/variant_radar_profiles.png")

# ----------------- 2. RESIDUE CO-VARIANCE HEATMAP -----------------
def draw_residue_covariance():
    print("[..] Rezidü Kovaryans Isı Haritası çiziliyor...")
    res_path = os.path.join(DATA, "pmm2_residue_features.csv")
    if not os.path.exists(res_path):
        return
    df = pd.read_csv(res_path)
    
    cols = ["rsa", "dist_activator", "dist_mg", "dist_dimer_interface", "conservation", "isasa", "displacement"]
    df_sub = df[cols].fillna(0.0)
    
    corr = df_sub.corr()
    
    fig, ax = plt.subplots(figsize=(7, 6))
    im = ax.imshow(corr, cmap="coolwarm", vmin=-1.0, vmax=1.0)
    
    ax.set_xticks(range(len(cols))); ax.set_xticklabels(cols, rotation=45, ha="right", fontsize=9)
    ax.set_yticks(range(len(cols))); ax.set_yticklabels(cols, fontsize=9)
    
    # Değerleri yazdır
    for i in range(len(cols)):
        for j in range(len(cols)):
            ax.text(j, i, f"{corr.iloc[i, j]:.2f}", ha="center", va="center",
                     color="black" if abs(corr.iloc[i, j]) < 0.4 else "white")
                     
    ax.set_title("Rezidü Seviyesinde Biyofiziksel Kovaryans Matrisi (N=242)", fontsize=11, weight='bold', pad=15)
    plt.colorbar(im, label="Pearson Korelasyonu")
    plt.tight_layout()
    fig.savefig(os.path.join(RES, "residue_feature_correlation.png"), dpi=150)
    print("[ok] Rezidü kovaryans haritası çizildi -> results/residue_feature_correlation.png")

# ----------------- 3. 2D INTERACTION NETWORK -----------------
def draw_interaction_network():
    print("[..] 2D Etkileşim Ağı şeması çiziliyor...")
    pdb_path = os.path.join(STRUCT, "7O1B.pdb")
    if not os.path.exists(pdb_path):
        return
        
    parser = PDBParser(QUIET=True)
    struct = parser.get_structure("7O1B", pdb_path)
    model = struct[0]
    
    chain_a = model['A']
    chain_b = model['B']
    
    basic_res = ("ARG", "LYS", "HIS")
    acidic_res = ("ASP", "GLU")
    
    hbonds = []
    salt_bridges = []
    
    # Bağları hesapla
    for r_a in chain_a:
        if r_a.id[0] != " ": continue
        for r_b in chain_b:
            if r_b.id[0] != " ": continue
            
            for a_atom in r_a:
                for b_atom in r_b:
                    dist = a_atom - b_atom
                    if dist <= 4.0:
                        # Tuz köprüsü
                        is_basic_a = r_a.resname in basic_res and a_atom.element == "N"
                        is_acidic_b = r_b.resname in acidic_res and b_atom.element == "O"
                        is_acidic_a = r_a.resname in acidic_res and a_atom.element == "O"
                        is_basic_b = r_b.resname in basic_res and b_atom.element == "N"
                        if (is_basic_a and is_acidic_b) or (is_acidic_a and is_basic_b):
                            salt_bridges.append((f"{r_a.resname}{r_a.id[1]}", f"{r_b.resname}{r_b.id[1]}"))
                    if dist <= 3.2:
                        # Hidrojen bağı
                        if a_atom.element in ("N", "O") and b_atom.element in ("N", "O"):
                            hbonds.append((f"{r_a.resname}{r_a.id[1]}", f"{r_b.resname}{r_b.id[1]}"))
                            
    unique_bridges = sorted(list(set(salt_bridges)))
    unique_hbonds = sorted(list(set(hbonds)))
    
    # Grafik çizimi
    fig, ax = plt.subplots(figsize=(8, 10))
    
    # Etkileşen benzersiz rezidüleri topla
    nodes_a = sorted(list(set([x[0] for x in unique_bridges + unique_hbonds])))
    nodes_b = sorted(list(set([x[1] for x in unique_bridges + unique_hbonds])))
    
    # Koordinatları tanımla
    pos_a = {node: (1, idx) for idx, node in enumerate(nodes_a)}
    pos_b = {node: (2, idx) for idx, node in enumerate(nodes_b)}
    
    # Barları ve düğümleri çiz
    for node, (x, y) in pos_a.items():
        ax.scatter(x, y, s=150, color="#8b5cf6", edgecolors='black', zorder=3)
        ax.text(x - 0.05, y, node, ha='right', va='center', fontsize=8, weight='bold', color="#1e293b")
        
    for node, (x, y) in pos_b.items():
        ax.scatter(x, y, s=150, color="#3b82f6", edgecolors='black', zorder=3)
        ax.text(x + 0.05, y, node, ha='left', va='center', fontsize=8, weight='bold', color="#1e293b")
        
    # Kenarları (Bağları) çiz
    # Hidrojen bağları (yeşil kesikli)
    for edge in unique_hbonds:
        ya = pos_a[edge[0]][1]
        yb = pos_b[edge[1]][1]
        ax.plot([1, 2], [ya, yb], color="#10b981", linestyle="--", alpha=0.6, lw=1.2, zorder=1)
        
    # Tuz köprüleri (kırmızı düz kalın)
    for edge in unique_bridges:
        ya = pos_a[edge[0]][1]
        yb = pos_b[edge[1]][1]
        ax.plot([1, 2], [ya, yb], color="#ef4444", linestyle="-", alpha=0.9, lw=2.5, zorder=2)
        
    ax.set_xlim(0.5, 2.5)
    ax.set_ylim(-1, max(len(nodes_a), len(nodes_b)))
    ax.set_xticks([1, 2])
    ax.set_xticklabels(['Zincir A (Chain A)', 'Zincir B (Chain B)'], fontsize=10, weight='bold')
    ax.set_yticks([])
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['bottom'].set_visible(False)
    ax.spines['left'].set_visible(False)
    # Legend
    legend_elements = [
        plt.Line2D([0], [0], color='#ef4444', lw=3, label='Tuz Köprüsü (Salt Bridge)'),
        plt.Line2D([0], [0], color='#10b981', lw=1.5, linestyle='--', label='Hidrojen Bağı (Hydrogen Bond)')
    ]
    ax.legend(handles=legend_elements, loc='upper center', bbox_to_anchor=(0.5, -0.02), ncol=2, fontsize=8)
    
    plt.title("PMM2 Homodimer Arayüzü Bağ Bağlantı Ağı (2D Interaction Network)", fontsize=11, weight='bold', pad=15)
    plt.tight_layout()
    fig.savefig(os.path.join(RES, "dimer_interaction_network.png"), dpi=150)
    print("[ok] Dimer etkileşim ağı grafiği çizildi -> results/dimer_interaction_network.png")

def main():
    draw_radar_chart()
    draw_residue_covariance()
    draw_interaction_network()

if __name__ == "__main__":
    main()
