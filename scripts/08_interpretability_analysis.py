#!/usr/bin/env python3
"""
PMM2-CDG Rescuability Projesi
Adım 08: Yorumlanabilirlik, Hiyerarşik Kümeleme ve Patojenik Sıcak Nokta (Hotspot) Analizleri.

Bu betik:
  1. GCN modelinin öğrendiklerini açıklamak için öznitelikler ile tahmin edilen sınıflar 
     arasındaki istatistiksel korelasyonu hesaplar ve XAI ısı haritasını çizdirir.
  2. Varyantları biyofiziksel ve yapısal özelliklerine göre kümeleyip varyant clustermap grafiğini çizdirir.
  3. ClinVar varyant yoğunluğunu kayan pencere yöntemiyle hesaplayıp protein sekansı üzerindeki 
     patojenik sıcak noktaları (hotspots) haritalandırır.
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.cluster.hierarchy import linkage, dendrogram

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, "data")
RES = os.path.join(BASE, "results")
os.makedirs(RES, exist_ok=True)

FEATURES = ["rsa", "dist_activator", "dist_mg", "dist_dimer_interface", "conservation", "isasa", "grantham", "charge_delta", "volume_delta", "displacement"]
CLASSES = ["folding-core", "cap-folding", "dimerization", "activator-binding", "catalysis"]

def run_xai_analysis(df):
    """Explainable AI (XAI): Özellikler ile GCN tahmin sınıfları arasındaki korelasyonu çıkarır."""
    print("[..] XAI Korelasyon Analizi yapiliyor...")
    
    # Sınıfları tekil ikili sütunlara çevir (One-hot encoding)
    for c in CLASSES:
        df[f"class_{c}"] = (df["mechanism_predicted"] == c).astype(float)
        
    # Özellikler ve Sınıflar arası korelasyon matrisi
    corr_matrix = np.zeros((len(FEATURES), len(CLASSES)))
    
    for i, feat in enumerate(FEATURES):
        for j, cls in enumerate(CLASSES):
            f_vals = pd.to_numeric(df[feat], errors='coerce').fillna(0.0).values
            c_vals = df[f"class_{cls}"].values
            if np.std(f_vals) > 0 and np.std(c_vals) > 0:
                corr_matrix[i, j] = np.corrcoef(f_vals, c_vals)[0, 1]
                
    # Isı Haritası Çizimi
    fig, ax = plt.subplots(figsize=(7, 6))
    im = ax.imshow(corr_matrix, cmap="RdBu_r", vmin=-1.0, vmax=1.0)
    
    # Eksen etiketleri
    ax.set_xticks(range(len(CLASSES))); ax.set_xticklabels(CLASSES, rotation=45, ha="right", fontsize=9)
    ax.set_yticks(range(len(FEATURES))); ax.set_yticklabels(FEATURES, fontsize=9)
    
    # Değerleri kutulara yazdır
    for i in range(len(FEATURES)):
        for j in range(len(CLASSES)):
            ax.text(j, i, f"{corr_matrix[i, j]:.2f}", ha="center", va="center",
                     color="black" if abs(corr_matrix[i, j]) < 0.4 else "white")
                     
    ax.set_title("GCN Açıklanabilir Yapay Zeka (XAI) Korelasyon Analizi", fontsize=11, pad=15)
    plt.colorbar(im, label="Pearson Korelasyon Katsayısı")
    plt.tight_layout()
    fig.savefig(os.path.join(RES, "feature_class_correlation.png"), dpi=150)
    print("[ok] XAI ısı haritası kaydedildi -> results/feature_class_correlation.png")

def run_variant_clustering(df):
    """Biyofiziksel Varyant Kümeleme (Clustermap): Varyantları benzerliklerine göre gruplar."""
    print("[..] Hiyerarşik Kümeleme Analizi yapiliyor...")
    
    # Özellikleri normalize et (0-1 aralığına)
    X = df[FEATURES].apply(pd.to_numeric, errors='coerce').fillna(0.0).values
    X_min = X.min(axis=0)
    X_max = X.max(axis=0)
    X_denom = X_max - X_min
    X_denom[X_denom == 0] = 1.0
    X_norm = (X - X_min) / X_denom
    
    # Hiyerarşik Linkage (Ward metodu ile)
    Z = linkage(X_norm, method='ward')
    
    # Clustermap Görseli Çiz
    fig, (ax_dendro, ax_heat) = plt.subplots(2, 1, figsize=(10, 8), gridspec_kw={'height_ratios': [1, 3.5]})
    
    # 1. Dendrogram
    dendrogram(Z, ax=ax_dendro, labels=df["variant"].values, leaf_rotation=90, leaf_font_size=7)
    ax_dendro.set_title("PMM2 Varyantlarının Biyofiziksel Hiyerarşik Kümeleme Ağacı (Dendrogram)", fontsize=11)
    ax_dendro.set_ylabel("Mesafe")
    ax_dendro.set_yticks([])
    
    # Dendrogramdaki sıralamaya göre ısı haritasını çiz
    dendro_leaves = list(dendrogram(Z, no_plot=True)['leaves'])
    sorted_norm_X = X_norm[dendro_leaves]
    sorted_labels = df["variant"].values[dendro_leaves]
    
    # 2. Isı haritası
    im = ax_heat.imshow(sorted_norm_X.T, cmap="YlGnBu", aspect="auto")
    ax_heat.set_yticks(range(len(FEATURES))); ax_heat.set_yticklabels(FEATURES, fontsize=9)
    ax_heat.set_xticks(range(len(sorted_labels))); ax_heat.set_xticklabels(sorted_labels, rotation=90, fontsize=7)
    ax_heat.set_xlabel("Varyantlar (Biyofiziksel benzerliğe göre sıralanmış)")
    
    plt.colorbar(im, ax=ax_heat, orientation="horizontal", pad=0.15, label="Normalize Özellik Değerleri (0-1)")
    plt.tight_layout()
    fig.savefig(os.path.join(RES, "variant_clustering_heatmap.png"), dpi=150)
    print("[ok] Varyant kümeleme clustermap grafiği kaydedildi -> results/variant_clustering_heatmap.png")

def run_hotspot_analysis():
    """Mutasyon Sıcak Nokta (Hotspot) Yoğunluk Analizi: Kayan pencere ile ClinVar mutasyon dağılımı."""
    print("[..] ClinVar Patojenik Sıcak Nokta Analizi yapiliyor...")
    
    clinvar_path = os.path.join(DATA, "pmm2_clinvar_missense.csv")
    if not os.path.exists(clinvar_path):
        print("[uyari] ClinVar verisi bulunamadi, hotspot analizi atlaniyor.")
        return
        
    cv_df = pd.read_csv(clinvar_path)
    
    protein_len = 246
    mutation_counts = np.zeros(protein_len)
    
    # Her pozisyondaki mutasyon sayısını say
    for _, r in cv_df.iterrows():
        pos = int(r["position"])
        if 1 <= pos <= protein_len:
            mutation_counts[pos - 1] += 1
            
    # Kayan Pencere (Sliding Window) yoğunluğu: Pencere boyutu = 15 rezidü
    window_size = 15
    half_w = window_size // 2
    density = np.zeros(protein_len)
    
    for i in range(protein_len):
        start = max(0, i - half_w)
        end = min(protein_len, i + half_w + 1)
        density[i] = np.sum(mutation_counts[start:end])
        
    # Çizim
    fig, ax = plt.subplots(figsize=(10, 4.5))
    xx = np.arange(1, protein_len + 1)
    
    ax.plot(xx, density, color="#d62728", lw=2, label="Mutasyon Yoğunluğu (15-aa pencere)")
    ax.fill_between(xx, density, color="#d62728", alpha=0.15)
    
    # Bireysel mutasyon noktalarını (küçük çentikler halinde) tabana ekle
    mutated_positions = cv_df["position"].values
    ax.plot(mutated_positions, np.zeros_like(mutated_positions) - 0.2, '|', color="black", markersize=6, alpha=0.6, label="ClinVar Varyant Noktaları")
    
    # Kritik protein domainlerini göster (Core ve Cap domain sınırları)
    # Cap Domain: ~96-182. rezidüler
    ax.axvspan(96, 182, color="#ffd9a0", alpha=0.3, label="Cap Domain (96-182)")
    ax.text(139, max(density)*0.9, "Cap Domain\n(Kapak)", ha="center", fontsize=8, color="#a05000", weight="bold")
    ax.text(48, max(density)*0.9, "Core Domain (N)\n(Çekirdek)", ha="center", fontsize=8, color="#555", weight="bold")
    ax.text(214, max(density)*0.9, "Core Domain (C)\n(Çekirdek)", ha="center", fontsize=8, color="#555", weight="bold")
    
    ax.set_xlim(1, protein_len)
    ax.set_ylim(-0.5, max(density) + 1.0)
    ax.set_xlabel("PMM2 Amino Asit Pozisyonu (1-246)")
    ax.set_ylabel("Kümelenmiş Varyant Sayısı (Lokal Yoğunluk)")
    ax.set_title("PMM2 Proteini Üzerindeki Patojenik Missense Sıcak Noktaları (ClinVar Verisi)", fontsize=11)
    ax.legend(loc="upper right", fontsize=8)
    ax.grid(True, linestyle=":", alpha=0.5)
    
    plt.tight_layout()
    fig.savefig(os.path.join(RES, "pathogenic_hotspots.png"), dpi=150)
    print("[ok] Hotspot yoğunluk grafiği kaydedildi -> results/pathogenic_hotspots.png")

def main():
    feat_path = os.path.join(DATA, "pmm2_variants_with_features.csv")
    if not os.path.exists(feat_path):
        print("[hata] once classifier veya features calistirin.")
        return
        
    df = pd.read_csv(feat_path)
    
    # Analizleri koş
    run_xai_analysis(df)
    run_variant_clustering(df)
    run_hotspot_analysis()
    print("\n[bitti] Tüm yorumlanabilirlik ve downstream analizleri başarıyla tamamlandı!")

if __name__ == "__main__":
    main()
