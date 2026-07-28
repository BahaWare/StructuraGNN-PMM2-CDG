#!/usr/bin/env python3
"""
PMM2-CDG Rescuability Projesi
Adim 02: Yapisal ozellik cikarimi (INTERNET GEREKTIRIR -> Colab/yerel makinede kosun).

Ne yapar:
  1. PDB 7O1B (yabanil tip PMM2 + aktivator G16BP) yapisini indirir.
  2. Her rezidu icin yapisal ozellikleri hesaplar:
       - RSA (bagil cozunur yuzey alani) -> gomukluk/burial  [freesasa]
       - ikincil yapi                                        [DSSP]
       - aktivator (G16BP) bolgesine uzaklik
       - dimer arayuzune uzaklik
       - katalitik Mg iyonuna uzaklik
  3. Kuratlenmis varyantlari bu ozelliklere haritalar.
  4. Ozellik-temelli mekanizma sinifi TAHMINI uretir (kural-temelli).
  5. Uzman ground-truth ile karsilastirma icin tablo hazirlar.

Cikti:
  data/pmm2_residue_features.csv
  data/pmm2_variants_with_features.csv

Gereksinim: pip install biopython freesasa pandas ; ve DSSP (mkdssp) kurulu olmali.
  (Colab: !pip install biopython freesasa pandas ; !apt-get -y install dssp)
"""
import os
import sys
import urllib.request
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
STRUCT = os.path.join(BASE, "structures")
DATA = os.path.join(BASE, "data")
os.makedirs(STRUCT, exist_ok=True)

PDB_ID = "7O1B"  # WT + activator glucose-1,6-bisphosphate
PDB_PATH = os.path.join(STRUCT, f"{PDB_ID}.pdb")

# Maks. cozunur yuzey alanlari (Tien et al. 2013, theoretical) - RSA normalizasyonu icin
MAX_ASA = {
    "ALA": 129.0, "ARG": 274.0, "ASN": 195.0, "ASP": 193.0, "CYS": 167.0,
    "GLN": 225.0, "GLU": 223.0, "GLY": 104.0, "HIS": 224.0, "ILE": 197.0,
    "LEU": 201.0, "LYS": 236.0, "MET": 224.0, "PHE": 240.0, "PRO": 159.0,
    "SER": 155.0, "THR": 172.0, "TRP": 285.0, "TYR": 263.0, "VAL": 174.0,
}


def download_structure():
    if os.path.exists(PDB_PATH):
        print(f"[ok] {PDB_ID} zaten mevcut.")
        return
    url = f"https://files.rcsb.org/download/{PDB_ID}.pdb"
    print(f"[..] {url} indiriliyor")
    urllib.request.urlretrieve(url, PDB_PATH)
    print(f"[ok] indirildi -> {PDB_PATH}")


def compute_features():
    from Bio.PDB import PDBParser, NeighborSearch
    from Bio.PDB.DSSP import DSSP

    parser = PDBParser(QUIET=True)
    structure = parser.get_structure(PDB_ID, PDB_PATH)
    model = structure[0]

    # Zincirleri belirle (homodimer: genelde A ve B)
    chains = [c.id for c in model]
    print(f"[info] zincirler: {chains}")
    ref_chain = chains[0]

    # Temiz Monomer PDB yapısı yaz (sadece Chain A içerir)
    monomer_pdb_path = os.path.join(STRUCT, f"{PDB_ID}_monomer.pdb")
    with open(PDB_PATH) as fin, open(monomer_pdb_path, "w") as fout:
        for line in fin:
            if line.startswith("ATOM") or line.startswith("TER"):
                chain = line[21]
                if chain == ref_chain:
                    fout.write(line)

    # --- freesasa ile RSA (ya da Biopython SASA fallback) ---
    use_freesasa = False
    residue_areas = None
    residue_areas_mono = None
    mono_sasa_map = {}
    try:
        import freesasa
        sasa_struct = freesasa.Structure(PDB_PATH)
        sasa_result = freesasa.calc(sasa_struct)
        residue_areas = sasa_result.residueAreas()
        
        sasa_struct_mono = freesasa.Structure(monomer_pdb_path)
        sasa_result_mono = freesasa.calc(sasa_struct_mono)
        residue_areas_mono = sasa_result_mono.residueAreas()
        use_freesasa = True
    except ImportError:
        print("[info] freesasa modulu yuklu degil veya calismiyor. Biopython'in dahili SASA modulu (Shrake-Rupley algoritmasi) kullaniliyor.")
        from Bio.PDB.SASA import ShrakeRupley
        
        # Dimer SASA
        sr = ShrakeRupley()
        sr.compute(model, level="R")
        
        # Monomer SASA
        parser_mono = PDBParser(QUIET=True)
        structure_mono = parser_mono.get_structure(f"{PDB_ID}_mono", monomer_pdb_path)
        model_mono = structure_mono[0]
        sr_mono = ShrakeRupley()
        sr_mono.compute(model_mono, level="R")
        for residue_mono in model_mono[ref_chain]:
            if residue_mono.id[0] == " ":
                mono_sasa_map[residue_mono.id[1]] = residue_mono.sasa

    # --- DSSP ile ikincil yapi ---
    ss_map = {}
    try:
        dssp = DSSP(model, PDB_PATH)
        for key in dssp.keys():
            ch, resid = key
            ss_map[(ch, resid[1])] = dssp[key][2]  # ikincil yapi harfi
    except Exception as e:
        print(f"[uyari] DSSP calismadi ({e}); ikincil yapi bos birakiliyor.")

    # --- Ligand/iyon atomlari: aktivator (BG6/G16BP), Mg, ve diger zincir (dimer arayuz) ---
    atoms = list(model.get_atoms())
    ns = NeighborSearch(atoms)

    activator_atoms = [a for a in atoms if a.get_parent().resname in ("BG6", "G16", "AGP", "F6P", "M6P")]
    mg_atoms = [a for a in atoms if a.element == "MG"]
    other_chain_atoms = [a for a in atoms if a.get_parent().get_parent().id != ref_chain]

    def min_dist(residue, target_atoms):
        if not target_atoms:
            return None
        best = 1e9
        for ra in residue:
            for ta in target_atoms:
                d = ra - ta
                if d < best:
                    best = d
        return round(best, 2)

    rows = []
    for residue in model[ref_chain]:
        if residue.id[0] != " ":  # hetero/su atla
            continue
        resnum = residue.id[1]
        resname = residue.resname
        # RSA and iSASA
        rsa = None
        isasa = 0.0
        try:
            if use_freesasa:
                ra = residue_areas[ref_chain][str(resnum)]
                area_dimer = ra.total
                ra_mono = residue_areas_mono[ref_chain][str(resnum)]
                area_monomer = ra_mono.total
            else:
                area_dimer = residue.sasa
                area_monomer = mono_sasa_map.get(resnum, area_dimer)
                
            if resname in MAX_ASA:
                rsa = round(area_dimer / MAX_ASA[resname], 3)
            isasa = round(max(0.0, area_monomer - area_dimer), 3)
        except Exception:
            pass
        rows.append({
            "chain": ref_chain,
            "position": resnum,
            "resname": resname,
            "rsa": rsa,
            "isasa": isasa,
            "buried": (rsa is not None and rsa < 0.20),
            "sec_struct": ss_map.get((ref_chain, resnum), ""),
            "dist_activator": min_dist(residue, activator_atoms),
            "dist_mg": min_dist(residue, mg_atoms),
            "dist_dimer_interface": min_dist(residue, other_chain_atoms),
        })

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(DATA, "pmm2_residue_features.csv"), index=False)
    print(f"[ok] rezidu ozellikleri -> data/pmm2_residue_features.csv ({len(df)} rezidu)")
    return df


def rule_based_mechanism(row):
    """Yapisal ozelliklerden kural-temelli mekanizma sinifi tahmini.
    Bu KURALLAR bir baslangic hipotezidir; ground-truth ile kalibre edilecek."""
    if row.get("dist_activator") is not None and row["dist_activator"] <= 6:
        return "activator-binding"
    if row.get("dist_mg") is not None and row["dist_mg"] <= 6:
        return "catalysis"
    if row.get("dist_dimer_interface") is not None and row["dist_dimer_interface"] <= 5:
        return "dimerization"
    if row.get("buried"):
        return "folding-core"  # gomuk hidrofobik cekirdek
    return "surface/other"


def map_variants(feat_df):
    vpath = os.path.join(DATA, "pmm2_variants_curated.csv")
    if not os.path.exists(vpath):
        print("[uyari] once 01_build_dataset_and_pilot.py calistirin.")
        return
    vdf = pd.read_csv(vpath)
    feat_by_pos = {int(r["position"]): r for _, r in feat_df.iterrows()}
    out = []
    for _, v in vdf.iterrows():
        f = feat_by_pos.get(int(v["position"]), {})
        rec = dict(v)
        rec["rsa"] = f.get("rsa")
        rec["isasa"] = f.get("isasa")
        rec["buried"] = f.get("buried")
        rec["sec_struct"] = f.get("sec_struct")
        rec["dist_activator"] = f.get("dist_activator")
        rec["dist_mg"] = f.get("dist_mg")
        rec["dist_dimer_interface"] = f.get("dist_dimer_interface")
        rec["mechanism_predicted"] = rule_based_mechanism(f) if f is not None and len(f) else None
        out.append(rec)
    odf = pd.DataFrame(out)
    odf.to_csv(os.path.join(DATA, "pmm2_variants_with_features.csv"), index=False)
    print(f"[ok] varyant+ozellik -> data/pmm2_variants_with_features.csv")
    print(odf[["variant", "position", "rsa", "buried", "dist_activator",
               "dist_dimer_interface", "mechanism_predicted",
               "mechanism_expert_partial"]].to_string(index=False))


if __name__ == "__main__":
    download_structure()
    feat = compute_features()
    map_variants(feat)
    print("\n[bitti] Sonraki adim: 03_ddg_foldx.py (ΔΔG) ve 04_docking_prep.py")
