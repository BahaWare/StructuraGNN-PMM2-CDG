# Nihai Bilimsel Denetim

## Genel değerlendirme

**ready_for_tubitak_computational_submission_with_explicit_caveats**

Ana görülmemiş-rezidü sonucunun ham tahminlerden yeniden hesaplanan dengeli
doğruluğu **0.827**, macro F1 değeri **0.727**'tür.
Toplam 11 bütünlük kontrolünün 11 tanesi geçti.

## Otomatik bütünlük kontrolleri

- **PASS — verified_source_grain:** 41 rows / 41 unique variants
- **PASS — verified_row_traceability:** Every verified row has DOI and Table 1 provenance
- **PASS — extension_source_grain:** 101 rows / 101 unique Figure 5A variants
- **PASS — residue_leakage_barrier:** 31 training and 38 test residues are disjoint
- **PASS — locked_balanced_accuracy_recomputed:** Recomputed 0.826667; summary 0.827
- **PASS — locked_macro_f1_recomputed:** Recomputed 0.726667; summary 0.727
- **PASS — locked_candidate_identity:** Exactly p.D12H and p.I220V, both catalysis hypotheses
- **PASS — amenability_endpoint_boundary:** Endpoint explicitly excludes compound-specific/clinical response
- **PASS — cellular_rescue_underpower_disclosed:** Four-variant cellular audit is marked underpowered
- **PASS — negative_ablation_retained:** Mutation-aware terms were not promoted after a negative result
- **PASS — external_md_negative_control_retained:** External-MD mechanism transfer BA=0.115

## Savunulabilir ana sonuç

Yerel 3B yapısal geometriye dayalı dondurulmuş model, eğitimde hiç görülmeyen
38 rezidüdeki 46 varyantın beş mekanizma sınıfını **0.827 dengeli doğrulukla**
ayırt etti (%95 rezidü-bootstrap GA 0.693–0.922; macro F1 0.727;
etiket-permütasyon p=0.00005).

Bu sonuç varyant ve rezidü düzeyinde gerçek bir genelleme testidir. Eğitim ve
test etiketleri ortak yapısal literatür çerçevesine dayandığı için bağımsız
ıslak-laboratuvar mekanizma doğrulaması olarak sunulamaz.

## Bilgisayarla kapatılamayan kalan sınırlar

- **Mechanism labels share a structural-literature framework:** No sufficiently large independent wet-lab mechanism panel was found.
- **Compound-specific rescue validation has n=4 variants:** Additional compound-by-variant measurements require experiments.
- **Prospective candidates lack experimental mechanism assays:** The remaining confirmation is biochemical/cellular validation.

## Son karar

Proje, ıslak laboratuvar dışındaki mevcut kanıtlarla TÜBİTAK başvurusunda
paylaşılmaya hazırdır; klinik veya bileşik-özgü tedavi iddiası yapılmamalıdır.
Her dış sunumda `final_claims_registry.csv` içindeki izin verilen ifade sınırları
korunmalıdır.
