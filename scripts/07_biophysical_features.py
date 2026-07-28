#!/usr/bin/env python3
"""
PMM2-CDG Rescuability Projesi
Adım 07: Biyofiziksel Mutasyon Özelliklerinin (Grantham, Şarj ve Hacim Deltaları) Hesaplanması.

Bu betik:
  1. data/pmm2_variants_with_features.csv dosyasını okur.
  2. Her bir missense varyantı için yabanıl tip (WT) ve mutant amino asitleri ayrıştırır.
  3. Grantham Skoru formülünü kullanarak amino asitler arasındaki evrimsel/kimyasal mesafeyi hesaplar.
  4. Elektrostatik yük değişimi (charge_delta) ve sterik hacim değişimini (volume_delta) hesaplar.
  5. Bu biyofiziksel delta özelliklerini veri setine ekler.
"""
import os
import pandas as pd
import numpy as np

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, "data")

# Grantham formülü için amino asit özellikleri (Grantham 1974)
# v: Hacim (volume), p: Kutupluluk (polarity), c: Yan zincir karbon/atom kompozisyonu (composition)
VOLUMES = {'A': 88.6, 'R': 173.4, 'N': 114.1, 'D': 111.1, 'C': 108.5, 'Q': 143.8, 'E': 138.4,
           'G': 60.1, 'H': 153.2, 'I': 166.7, 'L': 166.7, 'K': 168.6, 'M': 162.9, 'F': 189.9,
           'P': 112.7, 'S': 89.0, 'T': 116.1, 'W': 227.8, 'Y': 193.6, 'V': 140.0}

POLARITIES = {'A': 8.1, 'R': 10.5, 'N': 11.6, 'D': 13.0, 'C': 5.5, 'Q': 10.5, 'E': 12.3,
              'G': 9.0, 'H': 10.4, 'I': 5.2, 'L': 4.9, 'K': 11.3, 'M': 5.7, 'F': 5.2,
              'P': 8.0, 'S': 9.2, 'T': 8.6, 'W': 5.4, 'Y': 6.2, 'V': 5.9}

COMPOSITIONS = {'A': 1, 'R': 6, 'N': 3, 'D': 3, 'C': 2, 'Q': 4, 'E': 4,
                'G': 0, 'H': 5, 'I': 4, 'L': 4, 'K': 5, 'M': 4, 'F': 7,
                'P': 3, 'S': 2, 'T': 3, 'W': 10, 'Y': 8, 'V': 3}

# Grantham formül katsayıları
ALPHA = 1.833e-3
BETA = 0.1018
GAMMA = 0.358

def grantham_distance(aa1, aa2):
    """Grantham Formülü ile iki amino asit arasındaki kimyasal/evrimsel mesafeyi hesaplar."""
    if aa1 not in VOLUMES or aa2 not in VOLUMES:
        return 0.0
    
    dv = VOLUMES[aa1] - VOLUMES[aa2]
    dp = POLARITIES[aa1] - POLARITIES[aa2]
    dc = COMPOSITIONS[aa1] - COMPOSITIONS[aa2]
    
    dist_sq = ALPHA * (dv ** 2) + BETA * (dp ** 2) + GAMMA * (dc ** 2)
    return round(np.sqrt(dist_sq) * 100, 2) # Ölçeklendirme (0-215 aralığına normalize etmek için)

def get_charge(aa):
    """Amino asidin pH 7'deki yükünü verir."""
    if aa in ('R', 'K', 'H'):
        return 1.0
    elif aa in ('D', 'E'):
        return -1.0
    return 0.0

def main():
    vpath = os.path.join(DATA, "pmm2_variants_with_features.csv")
    if not os.path.exists(vpath):
        print("[hata] once scripts/02_structural_features.py calistirin.")
        return

    df = pd.read_csv(vpath)
    
    granthams = []
    charge_deltas = []
    volume_deltas = []
    
    for idx, r in df.iterrows():
        wt = str(r["wt_aa"]).strip()
        mut = str(r["mut_aa"]).strip()
        
        # 1. Grantham Skoru
        g_score = grantham_distance(wt, mut)
        granthams.append(g_score)
        
        # 2. Şarj değişimi (mutant yükü - yabanıl yükü)
        c_wt = get_charge(wt)
        c_mut = get_charge(mut)
        charge_deltas.append(c_mut - c_wt)
        
        # 3. Hacim değişimi (mutant hacmi - yabanıl hacmi)
        v_wt = VOLUMES.get(wt, 0.0)
        v_mut = VOLUMES.get(mut, 0.0)
        volume_deltas.append(round(v_mut - v_wt, 2))
        
    df["grantham"] = granthams
    df["charge_delta"] = charge_deltas
    df["volume_delta"] = volume_deltas
    
    df.to_csv(vpath, index=False)
    print(f"[ok] Biyofiziksel mutasyon özellikleri eklendi -> {vpath}")
    print(df[["variant", "wt_aa", "mut_aa", "grantham", "charge_delta", "volume_delta"]].head(10).to_string(index=False))

if __name__ == "__main__":
    main()
