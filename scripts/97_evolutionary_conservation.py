#!/usr/bin/env python3
"""
PMM2-CDG Rescuability Projesi
Adım 07: Evrimsel Konservasyon Skoru (Conservation Score) Hesaplama.

Bu betik:
  1. UniProt REST API'sinden PMM2 proteininin çeşitli türlerdeki (insan, fare, sığır, 
     meyve sineği, maya vb.) homolog sekanslarını FASTA formatında indirir.
  2. İnsan PMM2 sekansını (O15305) referans alır.
  3. Biopython PairwiseAligner kullanarak her bir homolog sekansı insan sekansıyla hizalar.
  4. Her bir rezidü pozisyonu için evrimsel konservasyon (korunmuşluk) skorunu (0.0 - 1.0) hesaplar.
  5. Sonuçları data/pmm2_conservation.csv olarak kaydeder ve varyant veri setine gerçek bir 
     özellik (feature) olarak ekler.
"""
import os
import urllib.request
import urllib.parse
import pandas as pd
from Bio import SeqIO
from io import StringIO
from Bio.Align import PairwiseAligner

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, "data")
STRUCT = os.path.join(BASE, "structures")
os.makedirs(DATA, exist_ok=True)

def fetch_homologs():
    """UniProt'tan PMM2 genine ait homolog sekansları FASTA olarak çeker."""
    print("[..] UniProt'tan PMM2 homolog sekanslari indiriliyor...")
    q = urllib.parse.urlencode({
        'query': 'PMM2', 
        'format': 'fasta', 
        'size': 100
    })
    url = f"https://rest.uniprot.org/uniprotkb/search?{q}"
    try:
        with urllib.request.urlopen(url, timeout=30) as r:
            fasta_data = r.read().decode('utf-8')
        print(f"[ok] {fasta_data.count('>')} adet sekans basariyla indirildi.")
        return fasta_data
    except Exception as e:
        print(f"[hata] Sekanslar indirilemedi: {e}")
        return None

def compute_conservation(fasta_data):
    if not fasta_data:
        return None
        
    # FASTA parser
    records = list(SeqIO.parse(StringIO(fasta_data), "fasta"))
    
    # İnsan sekansını bul (Referans: O15305)
    ref_rec = None
    for r in records:
        if "O15305" in r.id or "PMM2_HUMAN" in r.id:
            ref_rec = r
            break
            
    if ref_rec is None:
        # Bulunamazsa ilk sekansı referans al (genelde insan en üstte gelir)
        ref_rec = records[0]
        print(f"[uyari] O15305 insan referansi bulunamadi, {ref_rec.id} referans aliniyor.")
        
    human_seq = str(ref_rec.seq)
    print(f"[info] Referans protein uzunlugu: {len(human_seq)} aa ({ref_rec.description[:40]}...)")
    
    # Hizalama parametreleri
    aligner = PairwiseAligner()
    aligner.mode = 'global'
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -1
    
    num_residues = len(human_seq)
    match_counts = [0] * num_residues
    total_counts = [0] * num_residues
    
    # Diğer sekansları hizala
    count_aligned = 0
    for r in records:
        if r.id == ref_rec.id:
            continue
            
        other_seq = str(r.seq)
        # Çok kısa/uzun sekansları veya fragmanları filtrele (PMM2 normalde ~240-260 aa)
        if len(other_seq) < 200 or len(other_seq) > 300:
            continue
            
        alignments = aligner.align(human_seq, other_seq)
        if not alignments:
            continue
            
        best = alignments[0]
        aligned_human = best[0]
        aligned_other = best[1]
        
        # Hizalamayı haritala
        human_idx = 0
        for char_human, char_other in zip(aligned_human, aligned_other):
            if char_human != '-':
                if char_other != '-':
                    total_counts[human_idx] += 1
                    if char_other == char_human:
                        match_counts[human_idx] += 1
                human_idx += 1
        count_aligned += 1
        
    print(f"[info] {count_aligned} homolog sekans ile hizalama yapildi.")
    
    # Konservasyon skorunu hesapla (Eşleşme sayısı / Toplam hizalanan sekans)
    scores = []
    for i in range(num_residues):
        if total_counts[i] > 0:
            score = round(match_counts[i] / total_counts[i], 3)
        else:
            score = 1.0 # Veri yoksa korunmuş kabul et
        scores.append({
            "position": i + 1,
            "wt_aa": human_seq[i],
            "conservation": score
        })
        
    return pd.DataFrame(scores)

def update_datasets(cons_df):
    if cons_df is None:
        return
        
    cons_file = os.path.join(DATA, "pmm2_conservation.csv")
    cons_df.to_csv(cons_file, index=False)
    print(f"[ok] Evrimsel konservasyon skorları kaydedildi -> data/pmm2_conservation.csv")
    
    # Diger veri setlerine entegre et
    # 1. pmm2_variants_with_features.csv
    vpath = os.path.join(DATA, "pmm2_variants_with_features.csv")
    if os.path.exists(vpath):
        vdf = pd.read_csv(vpath)
        # position sütunu üzerinden eşleştir
        vdf = vdf.merge(cons_df[["position", "conservation"]], on="position", how="left")
        vdf.to_csv(vpath, index=False)
        print(f"[ok] Konservasyon skorları varyant veri setine eklendi -> {vpath}")
        
    # 2. pmm2_residue_features.csv
    rpath = os.path.join(DATA, "pmm2_residue_features.csv")
    if os.path.exists(rpath):
        rdf = pd.read_csv(rpath)
        rdf = rdf.merge(cons_df[["position", "conservation"]], on="position", how="left")
        rdf.to_csv(rpath, index=False)
        print(f"[ok] Konservasyon skorları rezidü veri setine eklendi -> {rpath}")

def main():
    fasta = fetch_homologs()
    if fasta:
        cons_df = compute_conservation(fasta)
        update_datasets(cons_df)

if __name__ == "__main__":
    main()
