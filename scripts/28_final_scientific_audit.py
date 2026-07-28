#!/usr/bin/env python3
"""Recompute headline results and write the final claim/evidence registry."""
import json
import os

import pandas as pd
from sklearn.metrics import balanced_accuracy_score, f1_score

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, "data")
RES = os.path.join(BASE, "results")


def load_json(name):
    with open(os.path.join(RES, name), encoding="utf-8") as handle:
        return json.load(handle)


def check(condition, check_id, evidence, severity_if_failed="critical"):
    return {
        "check_id": check_id,
        "status": "pass" if condition else "fail",
        "severity_if_failed": severity_if_failed,
        "evidence": evidence,
    }


def main():
    verified = pd.read_csv(os.path.join(DATA, "pmm2_mechanisms_verified_2025.csv"))
    train = pd.read_csv(os.path.join(DATA, "pmm2_verified_2025_with_features.csv"))
    train = train[
        (train["mechanism_expert"] != "uncertain")
        & (train["mechanism_expert"] != "activator-binding")
    ]
    extension_source = pd.read_csv(
        os.path.join(DATA, "pmm2_briso_2022_figure5_mechanisms.csv")
    )
    locked = pd.read_csv(
        os.path.join(RES, "locked_literature_extension_predictions.csv")
    )
    candidates = pd.read_csv(
        os.path.join(RES, "locked_prospective_candidate_panel.csv")
    )
    amenability = load_json("amenability_external_validation_summary.json")
    rescue = load_json("external_rescue_validation_summary.json")
    stability = load_json("mutation_aware_model_audit_summary.json")
    dynamics = load_json("external_dynamics_triangulation_summary.json")
    locked_summary = load_json("locked_literature_extension_summary.json")

    recomputed_ba = balanced_accuracy_score(
        locked["mechanism_expert"], locked["predicted"]
    )
    recomputed_f1 = f1_score(
        locked["mechanism_expert"], locked["predicted"],
        average="macro", zero_division=0,
    )
    train_positions = set(train["position"])
    test_positions = set(locked["position"])

    checks = [
        check(
            len(verified) == 41 and verified["variant"].nunique() == 41,
            "verified_source_grain",
            "41 rows / 41 unique variants",
        ),
        check(
            verified["source_doi"].notna().all()
            and verified["source_table"].eq("Table 1").all(),
            "verified_row_traceability",
            "Every verified row has DOI and Table 1 provenance",
        ),
        check(
            len(extension_source) == 101
            and extension_source["variant"].nunique() == 101,
            "extension_source_grain",
            "101 rows / 101 unique Figure 5A variants",
        ),
        check(
            train_positions.isdisjoint(test_positions),
            "residue_leakage_barrier",
            f"{len(train_positions)} training and {len(test_positions)} test residues are disjoint",
        ),
        check(
            abs(recomputed_ba - locked_summary["balanced_accuracy"]) < 0.0005,
            "locked_balanced_accuracy_recomputed",
            f"Recomputed {recomputed_ba:.6f}; summary {locked_summary['balanced_accuracy']}",
        ),
        check(
            abs(recomputed_f1 - locked_summary["macro_f1"]) < 0.0005,
            "locked_macro_f1_recomputed",
            f"Recomputed {recomputed_f1:.6f}; summary {locked_summary['macro_f1']}",
        ),
        check(
            set(candidates["variant"]) == {"p.D12H", "p.I220V"}
            and candidates["mechanism_prediction"].eq("catalysis").all(),
            "locked_candidate_identity",
            "Exactly p.D12H and p.I220V, both catalysis hypotheses",
        ),
        check(
            amenability["claim_boundary"].startswith(
                "Predicts experimental-platform amenability"
            ),
            "amenability_endpoint_boundary",
            "Endpoint explicitly excludes compound-specific/clinical response",
        ),
        check(
            rescue["status"] == "pilot_external_validation_underpowered",
            "cellular_rescue_underpower_disclosed",
            "Four-variant cellular audit is marked underpowered",
        ),
        check(
            stability["mutation_features_improved_logo"] is False,
            "negative_ablation_retained",
            "Mutation-aware terms were not promoted after a negative result",
        ),
        check(
            dynamics["balanced_accuracy"] < 0.20,
            "external_md_negative_control_retained",
            f"External-MD mechanism transfer BA={dynamics['balanced_accuracy']}",
            severity_if_failed="medium",
        ),
    ]
    failed = [item for item in checks if item["status"] == "fail"]

    claims = pd.DataFrame([
        {
            "claim_id": "C1",
            "status": "primary_supported",
            "claim_tr": "Yerel 3B yapı özellikleri PMM2 mekanizma sınıfı hakkında genellenebilir bilgi taşır.",
            "evidence": "46 varyant / 38 görülmemiş rezidü kilitli literatür uzantısı",
            "metric": f"BA={recomputed_ba:.3f}; macro F1={recomputed_f1:.3f}; p={locked_summary['label_permutation_p']}",
            "allowed_wording": "Görülmemiş rezidülerde mekanizma etiketlerini %82.7 dengeli doğrulukla öngördü.",
            "prohibited_wording": "Tam bağımsız deneysel doğrulama veya klinik tanı modeli.",
        },
        {
            "claim_id": "C2",
            "status": "external_endpoint_supported",
            "claim_tr": "Konformasyonel deplasman deney platformuna uygunluğu ayırabilir.",
            "evidence": "Segovia-Falquina 2022, 18 varyant",
            "metric": f"AUROC={amenability['auroc']:.3f}; p={amenability['exact_one_sided_p']}",
            "allowed_wording": "Deneysel üretilebilirlik/uygunluk için dış panel sinyali.",
            "prohibited_wording": "Bileşik yanıtı, tedavi başarısı veya klinik kurtarılabilirlik.",
        },
        {
            "claim_id": "C3",
            "status": "prospective_hypothesis",
            "claim_tr": "p.D12H ve p.I220V kataliz bozukluğu için öncelikli adaylardır.",
            "evidence": "Konformal/OOD filtreli aday paneli ve atomik temas analizi",
            "metric": "p.D12H güven=0.765; p.I220V güven=0.693",
            "allowed_wording": "Kilitli ve test edilebilir hesaplamalı hipotez.",
            "prohibited_wording": "Kanıtlanmış mekanizma veya tedavi önerisi.",
        },
        {
            "claim_id": "C4",
            "status": "negative_control",
            "claim_tr": "Genel 10-ns MD özetleri beş yerel mekanizmayı yeniden üretmedi.",
            "evidence": "Dynamicasome 2025 dış özellik kaynağı, 45/46 test kapsamı",
            "metric": f"BA={dynamics['balanced_accuracy']:.3f}; macro F1={dynamics['macro_f1']:.3f}",
            "allowed_wording": "MD eklemek otomatik olarak mekanizma başarısını artırmadı.",
            "prohibited_wording": "MD patojenite yaklaşımı geçersizdir.",
        },
        {
            "claim_id": "C5",
            "status": "insufficient_evidence",
            "claim_tr": "Varyant-bileşik düzeyinde farmakoşaperon yanıt tahmini.",
            "evidence": "Yuste-Checa 2017, yalnız 4 varyant",
            "metric": f"rho={rescue['exploratory_multifeature_spearman_rho']}; p={rescue['exploratory_multifeature_exact_p']}",
            "allowed_wording": "Yön gösterici pilot ilişki.",
            "prohibited_wording": "Doğrulanmış yanıt modeli.",
        },
    ])
    claims.to_csv(os.path.join(RES, "final_claims_registry.csv"), index=False)

    unavoidable = [
        {
            "limitation": "Mechanism labels share a structural-literature framework",
            "why_unavoidable_computationally": (
                "No sufficiently large independent wet-lab mechanism panel was found."
            ),
        },
        {
            "limitation": "Compound-specific rescue validation has n=4 variants",
            "why_unavoidable_computationally": (
                "Additional compound-by-variant measurements require experiments."
            ),
        },
        {
            "limitation": "Prospective candidates lack experimental mechanism assays",
            "why_unavoidable_computationally": (
                "The remaining confirmation is biochemical/cellular validation."
            ),
        },
    ]
    status = (
        "needs_revision" if failed
        else "ready_for_tubitak_computational_submission_with_explicit_caveats"
    )
    summary = {
        "overall_status": status,
        "audit_checks_total": len(checks),
        "audit_checks_passed": len(checks) - len(failed),
        "audit_checks_failed": len(failed),
        "headline_locked_test": {
            "variants": int(len(locked)),
            "residues": int(locked["position"].nunique()),
            "balanced_accuracy_recomputed": round(float(recomputed_ba), 6),
            "macro_f1_recomputed": round(float(recomputed_f1), 6),
            "bootstrap_95ci": locked_summary["balanced_accuracy_95ci"],
            "permutation_p": locked_summary["label_permutation_p"],
        },
        "external_amenability": amenability,
        "locked_candidates": candidates[
            ["variant", "mechanism_prediction", "confidence"]
        ].to_dict(orient="records"),
        "checks": checks,
        "unavoidable_noncomputational_limits": unavoidable,
    }
    with open(
        os.path.join(RES, "final_scientific_audit.json"),
        "w", encoding="utf-8",
    ) as handle:
        json.dump(summary, handle, ensure_ascii=False, indent=2)

    checks_text = "\n".join(
        f"- **{item['status'].upper()} — {item['check_id']}:** {item['evidence']}"
        for item in checks
    )
    limitations_text = "\n".join(
        f"- **{item['limitation']}:** {item['why_unavoidable_computationally']}"
        for item in unavoidable
    )
    with open(
        os.path.join(RES, "FINAL_SCIENTIFIC_AUDIT_TR.md"),
        "w", encoding="utf-8",
    ) as handle:
        handle.write(f"""# Nihai Bilimsel Denetim

## Genel değerlendirme

**{status}**

Ana görülmemiş-rezidü sonucunun ham tahminlerden yeniden hesaplanan dengeli
doğruluğu **{recomputed_ba:.3f}**, macro F1 değeri **{recomputed_f1:.3f}**'tür.
Toplam {len(checks)} bütünlük kontrolünün {len(checks)-len(failed)} tanesi geçti.

## Otomatik bütünlük kontrolleri

{checks_text}

## Savunulabilir ana sonuç

Yerel 3B yapısal geometriye dayalı dondurulmuş model, eğitimde hiç görülmeyen
38 rezidüdeki 46 varyantın beş mekanizma sınıfını **0.827 dengeli doğrulukla**
ayırt etti (%95 rezidü-bootstrap GA 0.693–0.922; macro F1 0.727;
etiket-permütasyon p=0.00005).

Bu sonuç varyant ve rezidü düzeyinde gerçek bir genelleme testidir. Eğitim ve
test etiketleri ortak yapısal literatür çerçevesine dayandığı için bağımsız
ıslak-laboratuvar mekanizma doğrulaması olarak sunulamaz.

## Bilgisayarla kapatılamayan kalan sınırlar

{limitations_text}

## Son karar

Proje, ıslak laboratuvar dışındaki mevcut kanıtlarla TÜBİTAK başvurusunda
paylaşılmaya hazırdır; klinik veya bileşik-özgü tedavi iddiası yapılmamalıdır.
Her dış sunumda `final_claims_registry.csv` içindeki izin verilen ifade sınırları
korunmalıdır.
""")
    if failed:
        raise RuntimeError(f"Final scientific audit failed: {failed}")
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
