# PMM2 Mekanizma Atlası — Nihai Hesaplamalı Biyoinformatik Projesi

**TÜBİTAK 2204-A** için dondurulmuş, kanıt-öncelikli hesaplamalı biyoinformatik projesi.  
**Alan:** Biyoloji · **Tematik Alan:** Genetik ve Biyoteknoloji

---

## Amaç

PMM2-CDG missense varyantlarında mekanizma ve farmakoşaperon deney platformuna
uygunluğu; satır düzeyinde kaynak izlenebilirliği, rezidü-sızıntısız doğrulama,
dış deney panelleri, bootstrap güven aralıkları ve permütasyon testleriyle ölçmek.

**Nihai durum:** 11/11 otomatik bilimsel bütünlük kontrolü geçti. Ana kilitli test,
eğitimde hiç görülmeyen 38 rezidüdeki 46 varyantta **0.827 dengeli doğruluk**
(%95 GA 0.693–0.922; macro F1 0.727; p=0.00005) verdi. Ayrıntılı karar sınırları
`results/final_claims_registry.csv` içinde dondurulmuştur.

> ⚠️ **Önemli Not:** Sistemin ürettiği "Önceliklendirme Hipotez Skoru", farmakokinetiği ve klinik yanıt verisini **içermemektedir**. Islak laboratuvar doğrulaması gereken bir tarama önceliği hipotezi sunmaktadır.

---

## Klasör Yapısı

```
PMM2_CDG_projesi/
├── README.md
├── requirements.txt
├── .gitignore
├── run_pipeline.py          ← TEK KOMUTLA ÇALIŞTIRIR (aşağıya bak)
├── data/                    # Ham ve işlenmiş veri tabloları (CSV)
│   ├── pmm2_clinvar_missense.csv     (ClinVar'dan çekilen 97 varyant)
│   ├── pmm2_variants_curated.csv     (30 kuratlenmiş patojenik varyant)
│   ├── pmm2_variants_with_features.csv (242 rezidü, 10 özellik)
│   ├── pmm2_residue_features.csv     (rezidü başına yapısal özellikler)
│   ├── ground_truth_template.csv     (eski/geçici etiketler; yalnız kaynak uzlaşımı için)
│   ├── pmm2_mechanisms_verified_2025.csv (41 izlenebilir varyant)
│   └── pmm2_verified_2025_with_features.csv
│
├── scripts/                 # Pipeline adımları (00–12 + 97, 99)
│   ├── 00_fetch_clinvar_variants.py   ← ClinVar API çekimi
│   ├── 01_build_dataset_and_pilot.py  ← Kuratlenmiş veri seti + pilot grafik
│   ├── 02_structural_features.py      ← RSA, mesafe, ikincil yapı (PDB 7O1B)
│   ├── 03_openmm_md_simulation.py     ← OpenMM MD simülasyonu (opsiyonel)
│   ├── 04_ensemble_docking.py         ← Docking planı / Vina bağlanma skoru
│   ├── 05_gnn_mechanism_classifier.py ← PyTorch GCN eğitimi + mekanizma tahmini
│   ├── 06_rescuability_map.py         ← Önceliklendirme Hipotez Skoru haritası
│   ├── 07_biophysical_features.py     ← Grantham, yük, hacim deltaları
│   ├── 13_rigorous_validation.py      ← Eski etiketlerin güvenlik denetimi
│   ├── 14_experimental_preregistration.py ← Kör deney paneli ve ön-kayıt
│   ├── 15_build_verified_dataset.py   ← İzlenebilir 41-varyant veri seti
│   ├── 16_verified_modeling.py        ← Gruplu CV, ablasyon, GA, permütasyon
│   ├── 17_build_reproducibility_manifest.py ← SHA-256 ve sürüm manifesti
│   ├── 08_interpretability_analysis.py← XAI özellik-korelasyon ısı haritası
│   ├── 09_generate_dashboard.py       ← İnteraktif HTML dashboard (TR/EN)
│   ├── 10_conformational_change.py    ← Apo/Bound allosterik deplasman (7O0C–7O1B)
│   ├── 11_advanced_validations.py     ← ML kıyaslama + dimer bağ analizi
│   ├── 12_visual_extensions.py        ← Kümeleme haritası, radar, kovaryans
│   ├── 97_evolutionary_conservation.py← MSA'dan 77 ortoloğun konservasyon skoru
│   └── 99_fill_ground_truth.py        ← Ground truth şablon doldurma yardımcısı
│
├── structures/              # PDB yapıları (otomatik indirilir)
│   ├── 7O1B.pdb             (Bound homodimer — G16BP + Mg²⁺)
│   └── 7O0C.pdb             (Apo monomer)
│
├── models/                  # Eğitilmiş PyTorch modeli
│   └── gnn_mechanism_classifier.pt
│
└── results/                 # Üretilen grafik ve raporlar
    ├── rescuability_map.csv / .png
    ├── gnn_classification_report.txt
    ├── gnn_confusion_matrix.png
    ├── gnn_training_loss.png
    ├── model_benchmarking.png
    ├── feature_class_correlation.png
    ├── pathogenic_hotspots.png
    ├── variant_clustering_heatmap.png
    ├── variant_radar_profiles.png
    ├── dimer_interaction_network.png
    ├── residue_feature_correlation.png
    ├── structural_interactions_report.md
    └── dashboard.html
```

---

## Hızlı Başlangıç

### Tek Komutla Nihai Analizi Çalıştır (Önerilen)

```bash
# 1. Ortamı kur
pip install -r requirements.txt

# 2. Yalnız dondurulmuş, savunulabilir kanıt hattını çalıştır
python run_pipeline.py

# Tarihsel GNN/keşifsel çıktılar ayrıca gerekirse:
python run_pipeline.py --profile full
```

> **Not:** `run_pipeline.py` her adımı sırayla çalıştırır, çıktıları doğrular ve eksik dosya varsa durup ne yapman gerektiğini söyler.

Başarılı final koşusu ayrıca sanal ortamı, model ağırlıklarını ve eski GNN
grafiklerini içermeyen `results/TUBITAK_FINAL_PACKAGE.zip` teslim paketini üretir.

## Ana Bilimsel Sonuç

| Analiz | Sonuç | Kapsam |
|---|---:|---|
| Yapı-yalnız RBF-SVM | Dengeli doğruluk **0.668**, Macro F1 **0.671** | 35 varyant, 31 rezidü, 5 sınıf, gruplu 3-fold |
| %95 grup-bootstrap GA | **0.480–0.833** | Rezidü yeniden örneklemesi |
| Önceden belirlenmiş yapı+lojistik | Dengeli doğruluk **0.653**, **p=0.0033** | 300 rezidü-gruplu etiket permütasyonu |
| Kısıtlı dengeli Random Forest | LOGO dengeli doğruluk **0.820**, Macro F1 **0.836** | Post-selection iç doğrulama; %95 GA 0.645–0.967 |
| Tekrarlı grup doğrulaması | Ortalama **0.821 ± 0.070**, duyarlılık permütasyonu **p=0.0050** | 10 farklı grup bölünmesi; kilitli dış tekrar gerekli |
| Orman-boyutu kararlılık topluluğu | LOGO dengeli doğruluk/Macro F1 **0.887/0.887** | Post-selection duyarlılık analizi |
| Kararlılık topluluğu tekrarlı CV | **0.829 ± 0.074** | 10 rezidü-gruplu bölünme |
| Kilitli görülmemiş-rezidü testi | Dengeli doğruluk **0.827**, Macro F1 **0.727**, **p=0.00005** | 46 varyant / 38 tamamen yeni rezidü |
| Kilitli test %95 GA | **0.693–0.922** | Rezidü-gruplu bootstrap |
| Dış farmakoşaperon-uygunluk paneli | **AUROC 0.844**, %95 GA **0.600–1.000**, **p=0.0368** | 18 varyant; 816 kesin etiket permütasyonu |
| Dynamicasome dış MD negatif kontrolü | Dengeli doğruluk **0.115**, Macro F1 **0.122**, p=0.8808 | 45/46 kilitli test varyantı; önceden belirlenmiş lojistik model |
| Pilot hücresel kurtarma denetimi | Keşifsel rho **0.80**, kesin **p=0.333** | 4 varyant / 20 tedavi koşulu; yetersiz örneklem |
| Eski GCN | Tarihsel/keşifsel | Eski etiketler yalnız kaynak uzlaşımı için tutulur |

Ana bulgu: sekans ve mutasyon-delta özellikleri şans düzeyine yakınken 3B yapı özellikleri anlamlı mekanizma sinyali taşımaktadır.

Random Forest sonucu keşifsel model karşılaştırmasından sonra seçildiği için SVM sonucunun doğrudan yerine geçen bağımsız bir test değildir. Leave-one-residue-out ve tekrarlı grup doğrulaması iyileşmenin tek bir bölünmeye bağlı olmadığını gösterir; yine de yeni etiketlerle kilitli tekrar gereklidir.

## Somut Prospektif Sonuç

ClinVar'daki 97 missense varyantın 96'sı yapısal olarak skorlandı. Beş-orman kararlılık topluluğunun LOGO kalibrasyonunda %88.6 seçici doğruluk ve %100 kapsam sağlayan güven eşiği, tek sınıflı konformal tahmin kümesi ve yapısal dağılım-içi filtresi birlikte uygulandı. Briso-Montiano ve ark. 2022'de zaten haritalanmış 79 rezidü çıkarıldığında iki yeni mekanizma hipotezi kaldı:

- **p.D12H → kataliz bozukluğu** (güven 0.765)
- **p.I220V → kataliz bozukluğu** (güven 0.693)

İki varyant için de öncelikli doğrulama, bazal katalitik aktivite ölçümü ve farmakoşaperon negatif karşılaştırmasıdır. Bunlar klinik öneri değil, pipeline çalıştırılmadan önce literatürde mekanizma etiketi bulunmayan kilitli deney hipotezleridir.

Atomik ve elastik-ağ analizi p.D12H'nin Mg merkezine **1.84 Å** uzaklıkta, temas-ağı merkeziliğinde üst **%6.8** içinde ve düşük hareketli bir ağ düğümü olduğunu gösterdi. D→H değişimi yükü +2 ve yan-zincir hacmini +42.1 birim değiştirir. p.I220V, Mg merkezine **3.89 Å** ve katalitik D217'ye tek temas-ağı adımı uzaklıktadır. Bu sonuçlar kataliz hipotezini destekler ancak deneysel kanıt yerine geçmez.

Biyolojik olarak makul iki-aşamalı hiyerarşik model ayrıca negatif kontrol olarak denendi; dengeli doğruluk 0.820'den 0.680'e düştüğü için reddedildi.

Mutasyon-duyarlı fiziksel terimler de ayrı ablation olarak denendi. Mutasyon deltaları tek başına 0.111 dengeli doğrulukta kaldı; karmaşık mutasyon-yapı etkileşimleri 0.724 verdi ve yapı-yalnız modele üstün olmadı. Bu özellikler sınıflandırıcıyı şişirmek yerine p.D12H/p.I220V mekanizma kartlarında açıklayıcı kanıt olarak tutuldu.

Briso-Montiano ve ark. 2022 Şekil 5A'daki 101 varyant tam olarak yeniden yapılandırıldı: 93 mekanizma etiketi ve sekiz belirsiz kayıt. Eğitimde kullanılan tüm rezidüler çıkarıldıktan sonra kalan 46 varyant/38 rezidü, model ve eşikler değiştirilmeden kilitli test olarak kullanıldı. Dengeli doğruluk 0.827, Macro F1 0.727 ve permütasyon p=0.00005 bulundu. Bu gerçek bir görülmemiş-varyant/rezidü testidir; ancak eğitim ve test etiketleri aynı yapısal literatür çerçevesini paylaştığı için bağımsız ıslak-lab doğrulaması değildir.

Islam ve ark. 2025 Dynamicasome arşivindeki 1.454 PMM2 simülasyon satırı ayrıca
bağımsız özellik kaynağı olarak denetlendi. Depoda `p.A108E` için bir tam kopya
bulundu; 1.453 benzersiz varyantın on MD özelliğinde eksik değer yoktu.
Bu genel 10-ns MD özetleri beş yerel mekanizma sınıfını görülmemiş rezidülerde
yeniden üretmedi (BA 0.115). Negatif sonuç korunmuştur: MD eklemek otomatik olarak
mekanizma sınıflandırmasını iyileştirmemektedir.

---

## Veri Kaynakları ve Doğrulanabilirlik

| Veri | Kaynak | Betik |
|---|---|---|
| 97 missense varyant | NCBI ClinVar (Entrez API) | `00_fetch_clinvar_variants.py` |
| RSA, mesafeler, ikincil yapı | PDB **7O1B** — Shrake-Rupley | `02_structural_features.py` |
| iSASA (arayüz gömülülük farkı) | PDB 7O1B — monomer/dimer delta | `02_structural_features.py` |
| Allosterik deplasman (Å) | PDB 7O0C↔7O1B C-alpha hizalama | `10_conformational_change.py` |
| Konservasyon skoru | 77 ortoloğun MSA'sı (UniProt) | `97_evolutionary_conservation.py` |
| Grantham / yük / hacim | Biyokimya formülleri (1974 matrisi) | `07_biophysical_features.py` |
| 26 geçici mekanizma etiketi | Birden çok literatür kaynağı; bağımsız çift-kör transkripsiyon bekliyor | `ground_truth_template.csv` |
| 41 izlenebilir mekanizma kaydı | Oliveira ve ark. 2025 Table 1, DOI 10.1186/s13023-025-03669-5, PMCID PMC12042452 | `15_build_verified_dataset.py` |
| 18 varyantlık deneysel uygunluk paneli | Segovia-Falquina ve ark. 2022, DOI 10.1002/humu.24431 | `20_pharmacochaperone_amenability_validation.py` |
| 20 hücresel bileşik-doz yanıtı | Yuste-Checa ve ark. 2017 Table 4, DOI 10.1002/humu.23138 | `19_external_rescue_validation.py` |
| 1.454 dış MD özellik satırı | Islam ve ark. 2025, DOI 10.1038/s42003-025-08334-y; Figshare 10.6084/m9.figshare.29132102 | `27_external_dynamics_triangulation.py` |

---

## Önemli Bilimsel Uyarılar

- **Sentetik veri kullanılmamıştır.** Tüm betikler eksik giriş varsa net hata verir ve durur.
- **Önceliklendirme Hipotez Skoru** farmakokinetiği, klinik yanıt verisi veya ıslak lab deneyi içermez.
- Eski GCN sonucu ana kanıt değildir; eski ve izlenebilir etiketlerin ortak kayıtlardaki tam anlaşması yalnızca %57.1'dir.
- Ana doğrulama aynı rezidüdeki varyantları aynı fold içinde tutar ve `share with caveats` durumundadır.
- GCN değerlendirmesi **transductive** niteliktedir (aynı protein grafı tüm fold'larda paylaşılır).
- Varsayılan `python run_pipeline.py` komutu eski GNN ve kanıtsız hipotez-skoru
  hattını çalıştırmaz; bunlar yalnız tarihsel yeniden üretim için tutulur.
- Nihai paylaşım durumu ve bilgisayarla kapatılamayan sınırlar
  `results/FINAL_SCIENTIFIC_AUDIT_TR.md` içindedir.
- Ağ kısıtı: PDB/ClinVar indirmeleri için internet gereklidir; betikler kendi makinende veya Colab'da çalışır.
