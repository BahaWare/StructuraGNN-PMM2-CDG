#!/usr/bin/env python3
"""
PMM2-CDG Rescuability Projesi
Adım 10: Apo (PDB 7O0C) ve Bound (PDB 7O1B) Yapısal Hizalaması ve C-alpha Deplasman Analizi.

Bu betik:
  1. PDB veritabanından PMM2 apo yapısını (7O0C) indirir.
  2. Aktif yapı (7O1B) ile apo yapısının Chain A zincirlerini çakıştırır.
  3. Her bir rezidünün C-alpha atomunun apo durumdan aktif duruma geçerken katettiği 
     fiziksel mesafeyi (öklid uzaklığı - displacement) hesaplar.
  4. Sonuçları veri setine 'displacement' adında 10. bir yapısal dinamik özellik olarak kaydeder.
"""
import os
import urllib.request
import pandas as pd
from Bio.PDB import PDBParser, Superimposer

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, "data")
STRUCT = os.path.join(BASE, "structures")
os.makedirs(STRUCT, exist_ok=True)

def download_pdb(pdb_id):
    path = os.path.join(STRUCT, f"{pdb_id}.pdb")
    if not os.path.exists(path):
        print(f"[..] PDB {pdb_id} indiriliyor...")
        url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
        try:
            urllib.request.urlretrieve(url, path)
            print(f"[ok] PDB {pdb_id} indirildi.")
        except Exception as e:
            print(f"[hata] PDB {pdb_id} indirilemedi: {e}")
    else:
        print(f"[ok] PDB {pdb_id} zaten mevcut.")
    return path

def main():
    path_1b = os.path.join(STRUCT, "7O1B.pdb")
    path_0c = download_pdb("7O0C")
    
    if not os.path.exists(path_1b) or not os.path.exists(path_0c):
        print("[hata] PDB dosyalari eksik. Hizalama yapilamaz.")
        return
        
    print("[..] Apo (7O0C) ve Bound (7O1B) yapilari yukleniyor...")
    parser = PDBParser(QUIET=True)
    struct_1b = parser.get_structure("7O1B", path_1b)
    struct_0c = parser.get_structure("7O0C", path_0c)
    
    model_1b = struct_1b[0]
    model_0c = struct_0c[0]
    
    # Her iki yapıda da olan ortak C-alpha atomlarını topla
    ca_1b = []
    ca_0c = []
    
    res_1b = {r.id[1]: r for r in model_1b['A'] if r.id[0] == " " and "CA" in r}
    res_0c = {r.id[1]: r for r in model_0c['A'] if r.id[0] == " " and "CA" in r}
    
    common_positions = sorted(list(set(res_1b.keys()).intersection(set(res_0c.keys()))))
    print(f"[info] Hizalama icin {len(common_positions)} ortak rezidu bulundu.")
    
    for pos in common_positions:
        ca_1b.append(res_1b[pos]["CA"])
        ca_0c.append(res_0c[pos]["CA"])
        
    # Hizala (7O1B'yi sabit tut, 7O0C'yi hareket ettir)
    print("[..] Bio.PDB.Superimposer ile 3D hizalama yapiliyor...")
    super_imposer = Superimposer()
    super_imposer.set_atoms(ca_1b, ca_0c)
    super_imposer.apply(model_0c.get_atoms())
    
    print(f"[ok] Hizalama basarili. RMSD: {super_imposer.rms:.4f} Angstrom")
    
    # Her bir pozisyon için C-alpha mesafesini (deplasman) hesapla
    displacements = []
    for pos in common_positions:
        atom_1b = res_1b[pos]["CA"]
        atom_0c = res_0c[pos]["CA"]
        # Biopython'da iki atomun farkı aralarındaki mesafeyi verir
        dist = atom_1b - atom_0c
        displacements.append({
            "position": pos,
            "displacement": round(float(dist), 3)
        })
        
    disp_df = pd.DataFrame(displacements)
    disp_df.to_csv(os.path.join(DATA, "pmm2_displacement.csv"), index=False)
    print("[ok] Deplasman verileri kaydedildi -> data/pmm2_displacement.csv")
    
    # Diğer veri setlerine entegre et
    # 1. pmm2_residue_features.csv
    rpath = os.path.join(DATA, "pmm2_residue_features.csv")
    if os.path.exists(rpath):
        rdf = pd.read_csv(rpath)
        if "displacement" in rdf.columns:
            rdf = rdf.drop(columns=["displacement"])
        rdf = rdf.merge(disp_df, on="position", how="left")
        rdf.to_csv(rpath, index=False)
        print(f"[ok] Deplasman skoru rezidü tablosuna eklendi -> {rpath}")
        
    # 2. pmm2_variants_with_features.csv
    vpath = os.path.join(DATA, "pmm2_variants_with_features.csv")
    if os.path.exists(vpath):
        vdf = pd.read_csv(vpath)
        if "displacement" in vdf.columns:
            vdf = vdf.drop(columns=["displacement"])
        vdf = vdf.merge(disp_df, on="position", how="left")
        vdf.to_csv(vpath, index=False)
        print(f"[ok] Deplasman skoru varyant tablosuna eklendi -> {vpath}")

if __name__ == "__main__":
    main()
