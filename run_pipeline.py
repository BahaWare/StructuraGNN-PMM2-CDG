#!/usr/bin/env python3
"""
PMM2 Mekanizma Atlası — Uçtan Uca Pipeline Çalıştırıcısı
TÜBİTAK 2204-A / ISEF / EUCYS

Tüm pipeline adımlarını sırayla çalıştırır, her adımın çıktısını doğrular
ve eksik dosya/hata varsa net mesajla durur.

Kullanım:
    python run_pipeline.py              # Nihai, dondurulmuş bilimsel pipeline
    python run_pipeline.py --profile full  # Tarihsel/keşifsel adımlar dahil
    python run_pipeline.py --from 05   # 05. adımdan başla
    python run_pipeline.py --only 09   # Sadece dashboard üret
"""
import os
import sys
import subprocess
import argparse
import time

BASE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = os.path.join(BASE, "scripts")
DATA = os.path.join(BASE, "data")
RES = os.path.join(BASE, "results")
STRUCT = os.path.join(BASE, "structures")

# Her adımın beklenen çıktı dosyaları (veri doğrulama)
STEPS = [
    {
        "id": "00", "script": "00_fetch_clinvar_variants.py",
        "desc": "ClinVar'dan güncel PMM2 varyantlarını çek",
        "requires_internet": True,
        "outputs": ["data/pmm2_clinvar_missense.csv"],
        "optional": True,   # İnternet yoksa atlanabilir
    },
    {
        "id": "01", "script": "01_build_dataset_and_pilot.py",
        "desc": "Kuratlenmiş veri seti oluştur + pilot grafik",
        "requires_internet": False,
        "outputs": ["data/pmm2_variants_curated.csv"],
        "optional": False,
    },
    {
        "id": "02", "script": "02_structural_features.py",
        "desc": "PDB 7O1B'den yapısal öznitelikler çıkar (RSA, mesafeler, ikincil yapı)",
        "requires_internet": True,
        "outputs": [
            "data/pmm2_variants_with_features.csv",
            "data/pmm2_residue_features.csv",
            "structures/7O1B.pdb",
        ],
        "optional": False,
    },
    {
        "id": "07", "script": "07_biophysical_features.py",
        "desc": "Biyofiziksel mutasyon deltaları hesapla (Grantham, yük, hacim)",
        "requires_internet": False,
        "outputs": [],   # In-place günceller
        "optional": False,
    },
    {
        "id": "97", "script": "97_evolutionary_conservation.py",
        "desc": "77 ortoloğun MSA'sından evrimsel konservasyon skorlarını hesapla",
        "requires_internet": True,
        "outputs": [],
        "optional": True,
    },
    {
        "id": "10", "script": "10_conformational_change.py",
        "desc": "Apo/Bound allosterik deplasman hesapla (7O0C ↔ 7O1B)",
        "requires_internet": True,
        "outputs": ["structures/7O0C.pdb"],
        "optional": True,
    },
    {
        "id": "05", "script": "05_gnn_mechanism_classifier.py",
        "desc": "PyTorch GCN modelini eğit ve mekanizma tahminleri üret",
        "requires_internet": False,
        "outputs": [
            "models/gnn_mechanism_classifier.pt",
            "results/gnn_classification_report.txt",
            "results/gnn_confusion_matrix.png",
            "results/gnn_training_loss.png",
        ],
        "optional": False,
    },
    {
        "id": "06", "script": "06_rescuability_map.py",
        "desc": "Önceliklendirme Hipotez Skoru haritası üret",
        "requires_internet": False,
        "outputs": [
            "results/rescuability_map.csv",
            "results/rescuability_map.png",
        ],
        "optional": False,
    },
    {
        "id": "08", "script": "08_interpretability_analysis.py",
        "desc": "XAI özellik-sınıf korelasyon ısı haritası",
        "requires_internet": False,
        "outputs": ["results/feature_class_correlation.png"],
        "optional": False,
    },
    {
        "id": "11", "script": "11_advanced_validations.py",
        "desc": "ML kıyaslama (GCN vs SVM vs LR) + dimer bağ analizi",
        "requires_internet": False,
        "outputs": [
            "results/model_benchmarking.png",
            "results/structural_interactions_report.md",
        ],
        "optional": False,
    },
    {
        "id": "13", "script": "13_rigorous_validation.py",
        "desc": "Rezidu-gruplu dogrulama, ablation ve guven araliklari",
        "requires_internet": False,
        "outputs": [
            "results/ground_truth_audit.csv",
            "results/rigorous_validation_metrics.csv",
            "results/rigorous_validation_report.md",
            "results/rigorous_ablation_validation.png",
        ],
        "optional": False,
    },
    {
        "id": "15", "script": "15_build_verified_dataset.py",
        "desc": "Izlenebilir 2025 mekanizma veri setini ve kaynak uzlasimini uret",
        "requires_internet": False,
        "outputs": [
            "data/pmm2_mechanisms_verified_2025.csv",
            "data/pmm2_verified_2025_with_features.csv",
            "results/ground_truth_source_reconciliation.csv",
        ],
        "optional": False,
    },
    {
        "id": "16", "script": "16_verified_modeling.py",
        "desc": "Izlenebilir etiketlerle gruplu modelleme ve permutasyon testi",
        "requires_internet": False,
        "outputs": [
            "results/verified_grouped_validation_metrics.csv",
            "results/verified_model_validation.png",
            "results/verified_model_report.md",
            "results/verified_model_summary.json",
        ],
        "optional": False,
    },
    {
        "id": "14", "script": "14_experimental_preregistration.py",
        "desc": "Kor deney aday paneli ve on-kayitli deney protokolu",
        "requires_internet": False,
        "outputs": [
            "results/preregistered_experimental_panel.csv",
            "results/experimental_preregistration.md",
        ],
        "optional": False,
    },
    {
        "id": "18", "script": "18_verify_source_table.py",
        "desc": "Europe PMC JATS Table 1 ile canli kaynak dogrulamasi",
        "requires_internet": True,
        "outputs": ["results/source_table_live_verification.csv"],
        "optional": True,
    },
    {
        "id": "19", "script": "19_external_rescue_validation.py",
        "desc": "Yayinlanmis hucre yanitlariyla dis kurtarma kaniti denetimi",
        "requires_internet": False,
        "optional": False,
        "outputs": [
            "data/pmm2_rescue_evidence_2017.csv",
            "results/external_rescue_variant_audit.csv",
            "results/external_rescue_validation_summary.json",
            "results/external_rescue_validation_report.md",
            "results/external_rescue_validation.png",
        ],
    },
    {
        "id": "20", "script": "20_pharmacochaperone_amenability_validation.py",
        "desc": "18-varyant dis deney panelinde farmakosaperon uygunluk dogrulamasi",
        "requires_internet": False,
        "optional": False,
        "outputs": [
            "data/pmm2_pharmacochaperone_amenability_2022.csv",
            "results/amenability_external_validation_metrics.csv",
            "results/amenability_external_validation_summary.json",
            "results/amenability_external_validation_report.md",
            "results/amenability_external_validation.png",
        ],
    },
    {
        "id": "21", "script": "21_robust_tree_validation.py",
        "desc": "Kisitli agac toplulugunda leave-one-residue-out ve tekrarli grup dogrulamasi",
        "requires_internet": False,
        "optional": False,
        "outputs": [
            "results/robust_tree_logo_predictions.csv",
            "results/robust_tree_repeated_group_cv.csv",
            "results/robust_tree_permutation_null.csv",
            "results/robust_tree_feature_importance.csv",
            "results/robust_tree_validation_summary.json",
            "results/robust_tree_validation_report.md",
            "results/robust_tree_validation.png",
        ],
    },
    {
        "id": "22", "script": "22_prospective_candidate_panel.py",
        "desc": "ClinVar varyantlari icin cekimserlik kontrollu kilitli prospektif aday paneli",
        "requires_internet": False,
        "optional": False,
        "outputs": [
            "data/pmm2_clinvar_97_with_structural_features.csv",
            "results/prospective_clinvar_mechanism_predictions.csv",
            "results/locked_prospective_candidate_panel.csv",
            "results/prospective_candidate_panel_summary.json",
            "results/prospective_candidate_panel_report.md",
            "results/prospective_candidate_panel.png",
            "results/prospective_unscored_variants.csv",
        ],
    },
    {
        "id": "23", "script": "23_candidate_mechanistic_analysis.py",
        "desc": "Kilitli adaylar icin atomik cevre, temas agi ve elastik normal mod analizi",
        "requires_internet": False,
        "optional": False,
        "outputs": [
            "results/locked_candidate_mechanistic_metrics.csv",
            "results/locked_candidate_local_contacts.csv",
            "results/p_D12H_mechanism_card.md",
            "results/p_I220V_mechanism_card.md",
            "results/locked_candidate_mechanistic_analysis.png",
            "results/locked_candidate_mechanistic_summary.json",
        ],
    },
    {
        "id": "24", "script": "24_error_and_hierarchy_audit.py",
        "desc": "Dogrudan model hata analizi ve hiyerarsik model negatif kontrolu",
        "requires_internet": False,
        "optional": False,
        "outputs": [
            "results/mechanism_error_audit.csv",
            "results/mechanism_class_error_summary.csv",
            "results/hierarchical_model_audit_summary.json",
            "results/mechanism_error_and_hierarchy_audit.png",
            "results/mechanism_error_and_hierarchy_report.md",
        ],
    },
    {
        "id": "25", "script": "25_mutation_aware_model_audit.py",
        "desc": "Mutasyon-duyarli fiziksel ozellik ve orman-kararlilik toplulugu denetimi",
        "requires_internet": False,
        "optional": False,
        "outputs": [
            "results/mutation_aware_feature_comparison.csv",
            "results/forest_stability_repeated_cv.csv",
            "results/forest_stability_logo_predictions.csv",
            "results/locked_candidate_mutation_disruption_profiles.csv",
            "results/mutation_aware_model_audit_summary.json",
            "results/mutation_aware_model_audit.png",
            "results/mutation_aware_model_audit_report.md",
        ],
    },
    {
        "id": "26", "script": "26_locked_literature_extension_validation.py",
        "desc": "Briso 2022 haritasinda hic gorulmemis rezidulerle kilitli literatur-genisleme testi",
        "requires_internet": False,
        "optional": False,
        "outputs": [
            "data/pmm2_briso_2022_figure5_mechanisms.csv",
            "results/locked_literature_extension_predictions.csv",
            "results/locked_literature_extension_class_metrics.csv",
            "results/locked_literature_extension_summary.json",
            "results/locked_literature_extension_validation.png",
            "results/locked_literature_extension_report.md",
        ],
    },
    {
        "id": "27", "script": "27_external_dynamics_triangulation.py",
        "desc": "Dynamicasome 2025 dis MD ozellikleriyle ortogonal negatif kontrol",
        "requires_internet": False,
        "optional": False,
        "outputs": [
            "data/pmm2_dynamicasome_2025_features.csv",
            "results/external_dynamics_mechanism_predictions.csv",
            "results/locked_candidate_external_dynamics_profiles.csv",
            "results/external_dynamics_triangulation_summary.json",
            "results/external_dynamics_triangulation_report.md",
            "results/external_dynamics_triangulation.png",
        ],
    },
    {
        "id": "28", "script": "28_final_scientific_audit.py",
        "desc": "Ana sayilari yeniden hesapla ve nihai iddia/kanit sicilini uret",
        "requires_internet": False,
        "optional": False,
        "outputs": [
            "results/final_scientific_audit.json",
            "results/final_claims_registry.csv",
            "results/FINAL_SCIENTIFIC_AUDIT_TR.md",
        ],
    },
    {
        "id": "17", "script": "17_build_reproducibility_manifest.py",
        "desc": "Dosya hashleri, surumler ve yeniden uretilebilirlik manifesti",
        "requires_internet": False,
        "outputs": ["results/reproducibility_manifest.json"],
        "optional": False,
    },
    {
        "id": "12", "script": "12_visual_extensions.py",
        "desc": "Kümeleme haritası, radar profilleri, kovaryans matrisi",
        "requires_internet": False,
        "outputs": [
            "results/variant_clustering_heatmap.png",
            "results/variant_radar_profiles.png",
            "results/residue_feature_correlation.png",
            "results/dimer_interaction_network.png",
            "results/pathogenic_hotspots.png",
        ],
        "optional": False,
    },
    {
        "id": "09", "script": "09_generate_dashboard.py",
        "desc": "Tarihsel/keşifsel HTML dashboard üret",
        "requires_internet": False,
        "outputs": ["results/dashboard.html"],
        "optional": False,
    },
    {
        "id": "29", "script": "29_generate_final_dashboard.py",
        "desc": "Nihai kanit-oncelikli TÜBİTAK dashboard'unu uret",
        "requires_internet": False,
        "outputs": ["results/dashboard.html"],
        "optional": False,
    },
    {
        "id": "30", "script": "30_build_tubitak_final_package.py",
        "desc": "Sanal ortam ve eski ciktilar olmadan temiz TÜBİTAK teslim ZIP'i uret",
        "requires_internet": False,
        "outputs": [
            "results/TUBITAK_FINAL_PACKAGE.zip",
            "results/TUBITAK_FINAL_PACKAGE_CONTENTS.txt",
        ],
        "optional": False,
    },
]

# Varsayilan profil yalnız dondurulmuş, izlenebilir ve jüri önünde savunulabilir
# analizleri çalıştırır. Eski GNN/hipotez-skoru hattı yalnız --profile full ile
# tarihsel yeniden üretim amacıyla tutulur.
FINAL_STEP_IDS = [
    "15", "16", "19", "20", "21", "22", "23", "24", "25", "26",
    "27", "28", "17", "29", "30",
]

def validate_schema(csv_path, required_cols):
    """CSV dosyasının gerekli sütunları içerip içermediğini kontrol et."""
    try:
        import pandas as pd
        df = pd.read_csv(csv_path, nrows=1)
        missing = [c for c in required_cols if c not in df.columns]
        return missing
    except Exception as e:
        return [f"OKUMA HATASI: {e}"]


def run_step(step, python_exe):
    script_path = os.path.join(SCRIPTS, step["script"])
    if not os.path.exists(script_path):
        print(f"  [HATA] Betik bulunamadı: {script_path}")
        return False

    print(f"\n{'='*60}")
    print(f"  Adım {step['id']}: {step['desc']}")
    if step.get("requires_internet"):
        print(f"  [!] Bu adım internet bağlantısı gerektirebilir.")
    print(f"{'='*60}")

    t0 = time.time()
    result = subprocess.run(
        [python_exe, script_path],
        cwd=BASE,
        capture_output=False,
    )
    elapsed = time.time() - t0

    if result.returncode != 0:
        if step.get("optional"):
            print(f"  [UYARI] Adım {step['id']} başarısız (opsiyonel, devam ediliyor). ({elapsed:.1f}s)")
            return True
        else:
            print(f"  [HATA] Adım {step['id']} başarısız! (Çıkış kodu: {result.returncode})")
            return False

    # Beklenen çıktıları doğrula
    missing_outputs = []
    for out in step.get("outputs", []):
        full_path = os.path.join(BASE, out)
        if not os.path.exists(full_path):
            missing_outputs.append(out)

    if missing_outputs:
        print(f"  [UYARI] Bazı beklenen çıktılar üretilmedi: {missing_outputs}")
    else:
        print(f"  [OK] Adım {step['id']} tamamlandı. ({elapsed:.1f}s)")

    return True


def main():
    parser = argparse.ArgumentParser(description="PMM2 Mekanizma Atlası Pipeline Çalıştırıcısı")
    parser.add_argument(
        "--profile", choices=["final", "full"], default="final",
        help="'final' savunulabilir dondurulmuş analizleri; 'full' tarihsel adımları da çalıştırır",
    )
    parser.add_argument("--from", dest="from_step", default=None,
                        help="Bu adım ID'sinden başla (örn. --from 05)")
    parser.add_argument("--only", dest="only_step", default=None,
                        help="Sadece bu adımı çalıştır (örn. --only 09)")
    parser.add_argument("--skip-optional", action="store_true",
                        help="Opsiyonel adımları atla")
    args = parser.parse_args()

    python_exe = sys.executable

    print("\n" + "="*60)
    print("  PMM2 Mekanizma Atlası Pipeline Başlatılıyor")
    print(f"  Python: {python_exe}")
    print(f"  Çalışma dizini: {BASE}")
    print("="*60)

    # Temel dizinler
    for d in [DATA, RES, STRUCT, os.path.join(BASE, "models")]:
        os.makedirs(d, exist_ok=True)

    steps_to_run = (
        STEPS if args.profile == "full"
        else [step for step in STEPS if step["id"] in FINAL_STEP_IDS]
    )

    if args.only_step:
        steps_to_run = [s for s in STEPS if s["id"] == args.only_step]
        if not steps_to_run:
            print(f"[HATA] Adım ID '{args.only_step}' bulunamadı.")
            sys.exit(1)
    elif args.from_step:
        ids = [s["id"] for s in steps_to_run]
        if args.from_step not in ids:
            print(
                f"[HATA] Adım ID '{args.from_step}' seçili '{args.profile}' "
                "profilinde bulunamadı."
            )
            sys.exit(1)
        start_idx = ids.index(args.from_step)
        steps_to_run = steps_to_run[start_idx:]

    if args.skip_optional:
        steps_to_run = [s for s in steps_to_run if not s.get("optional")]

    failed = []
    for step in steps_to_run:
        success = run_step(step, python_exe)
        if not success:
            failed.append(step["id"])
            print(f"\n[DURULUYOR] Adım {step['id']} başarısız. Lütfen hatayı düzelt ve tekrar dene.")
            print(f"  Kısmi başlangıç için: python run_pipeline.py --from {step['id']}")
            sys.exit(1)

    print("\n" + "="*60)
    if failed:
        print(f"  [UYARI] Başarısız adımlar: {failed}")
    else:
        print("  ✅ Tüm adımlar başarıyla tamamlandı!")
        print(f"  Dashboard: results/dashboard.html")
        print(f"  Nihai denetim: results/final_scientific_audit.json")
        print(f"  Ana kilitli test: results/locked_literature_extension_summary.json")
        print(f"  Teslim paketi: results/TUBITAK_FINAL_PACKAGE.zip")
    print("="*60 + "\n")


if __name__ == "__main__":
    main()
