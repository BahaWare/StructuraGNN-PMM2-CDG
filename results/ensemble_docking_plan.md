# PMM2 Dimer Arayüzü Ensemble Docking Protokolü

## 1. Grid Box Tanımı (Izgara Kutusu)
Dimer arayüzündeki allosterik cebi kaplayacak ızgara kutusu parametreleri:
- **Merkez (Center)**: X = -62.292, Y = -21.898, Z = -8.222
- **Boyutlar (Size)**: X = 20 Å, Y = 20 Å, Z = 20 Å (Hacim: 8000 Å³)

## 2. MD Snapshot Listesi (Alıcı Yapıları)
Konformasyonel çeşitliliği taramak için MD simülasyonundan çıkarılan alıcı (receptor) dosyaları:
- `structures/ensemble/pmm2_snapshot_1.pdbqt` (Equilibrium MD Snapshot)
- `structures/ensemble/pmm2_snapshot_2.pdbqt` (Equilibrium MD Snapshot)
- `structures/ensemble/pmm2_snapshot_3.pdbqt` (Equilibrium MD Snapshot)
- `structures/ensemble/pmm2_snapshot_4.pdbqt` (Equilibrium MD Snapshot)
- `structures/ensemble/pmm2_snapshot_5.pdbqt` (Equilibrium MD Snapshot)

## 3. Ensemble Docking Otomasyon Döngüsü (Vina script)
```bash
#!/bin/bash
# Birden çok snapshot için ligand kütüphanesini tarar ve ortalama skoru hesaplar
LIGAND_DIR="ligands/"
RECEPTOR_DIR="structures/ensemble/"
OUT_DIR="results/docking_runs/"
mkdir -p $OUT_DIR

for ligand in $LIGAND_DIR/*.pdbqt; do
    lig_name=$(basename "$ligand" .pdbqt)
    total_score=0
    count=0
    
    for receptor in $RECEPTOR_DIR/*.pdbqt; do
        rec_name=$(basename "$receptor" .pdbqt)
        out_pdbqt="$OUT_DIR/${lig_name}_on_${rec_name}.pdbqt"
        
        # Vina komutunu koş
        vina --receptor "$receptor" --ligand "$ligand" \
             --center_x -62.292 --center_y -21.898 --center_z -8.222 \
             --size_x 20 --size_y 20 --size_z 20 \
             --exhaustiveness 12 --out "$out_pdbqt" > temp_vina.txt
             
        # En iyi bağlanma enerjisini (mode 1 affinity) çek
        score=$(grep -m 1 "   1      " temp_vina.txt | awk '{print $2}')
        if [ ! -z "$score" ]; then
            echo "Ligand $lig_name on $rec_name: $score kcal/mol"
            total_score=$(echo "$total_score + $score" | bc)
            count=$((count + 1))
        fi
    done
    
    # Ensemble Ortalama Puanını hesapla
    if [ $count -gt 0 ]; then
        avg_score=$(echo "scale=2; $total_score / $count" | bc)
        echo "$lig_name, $avg_score" >> results/ensemble_docking_results.csv
    fi
done
```

## 4. Bilimsel Yorum
Bu ensemble docking protokolü, statik ligand-protein etkileşimi sınırlarını aşarak 
dimer arayüzündeki allosterik ceplerin dinamik daralma ve genişleme hareketlerini de kapsar. 
Elde edilen ortalama serbest enerji skoru, farmakoşaperon adaylarının in vivo etki gücüyle 
çok daha yüksek korelasyon gösterecektir.