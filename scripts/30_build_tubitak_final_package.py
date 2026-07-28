#!/usr/bin/env python3
"""Build a clean TÜBİTAK submission ZIP without environments or legacy outputs."""
import hashlib
import os
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

BASE = Path(__file__).resolve().parent.parent
RES = BASE / "results"
ZIP_PATH = RES / "TUBITAK_FINAL_PACKAGE.zip"
CONTENTS_PATH = RES / "TUBITAK_FINAL_PACKAGE_CONTENTS.txt"

ROOT_FILES = [
    ".gitignore", "README.md", "requirements.txt", "run_pipeline.py",
]
DIRECTORIES = ["scripts", "competition", "tests"]
DATA_FILES = [
    path for path in (BASE / "data").glob("*.csv")
]
DATA_FILES += [
    BASE / "data" / "dynamicasome_2025_supplement.zip",
]
STRUCTURE_FILES = [
    BASE / "structures" / "7O0C.pdb",
    BASE / "structures" / "7O1B.pdb",
]
RESULT_FILES = [
    "dashboard.html",
    "FINAL_SCIENTIFIC_AUDIT_TR.md",
    "final_scientific_audit.json",
    "final_claims_registry.csv",
    "reproducibility_manifest.json",
    "verified_model_summary.json",
    "verified_model_report.md",
    "verified_model_validation.png",
    "robust_tree_validation_summary.json",
    "robust_tree_validation_report.md",
    "robust_tree_validation.png",
    "mutation_aware_model_audit_summary.json",
    "mutation_aware_model_audit_report.md",
    "mutation_aware_model_audit.png",
    "locked_literature_extension_summary.json",
    "locked_literature_extension_report.md",
    "locked_literature_extension_validation.png",
    "locked_literature_extension_predictions.csv",
    "locked_literature_extension_class_metrics.csv",
    "amenability_external_validation_summary.json",
    "amenability_external_validation_report.md",
    "amenability_external_validation.png",
    "external_rescue_validation_summary.json",
    "external_rescue_validation_report.md",
    "external_rescue_validation.png",
    "prospective_candidate_panel_summary.json",
    "prospective_candidate_panel_report.md",
    "prospective_candidate_panel.png",
    "locked_prospective_candidate_panel.csv",
    "locked_candidate_mechanistic_summary.json",
    "locked_candidate_mechanistic_metrics.csv",
    "locked_candidate_mechanistic_analysis.png",
    "p_D12H_mechanism_card.md",
    "p_I220V_mechanism_card.md",
    "hierarchical_model_audit_summary.json",
    "mechanism_error_and_hierarchy_report.md",
    "mechanism_error_and_hierarchy_audit.png",
    "external_dynamics_triangulation_summary.json",
    "external_dynamics_triangulation_report.md",
    "external_dynamics_triangulation.png",
    "external_dynamics_mechanism_predictions.csv",
    "locked_candidate_external_dynamics_profiles.csv",
]


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def collect_files():
    files = [BASE / name for name in ROOT_FILES]
    for directory in DIRECTORIES:
        files.extend(
            path for path in (BASE / directory).rglob("*")
            if path.is_file()
            and "__pycache__" not in path.parts
            and path.suffix != ".pyc"
        )
    files.extend(DATA_FILES)
    files.extend(STRUCTURE_FILES)
    files.extend(RES / name for name in RESULT_FILES)
    unique = sorted({path.resolve() for path in files})
    missing = [str(path) for path in unique if not path.exists()]
    if missing:
        raise FileNotFoundError(f"Final package inputs missing: {missing}")
    return unique


def main():
    files = collect_files()
    rows = []
    with ZipFile(ZIP_PATH, "w", compression=ZIP_DEFLATED, compresslevel=9) as archive:
        for path in files:
            relative = path.relative_to(BASE).as_posix()
            archive.write(path, relative)
            rows.append(f"{sha256(path)}  {relative}")
    CONTENTS_PATH.write_text(
        "# SHA-256  relative_path\n" + "\n".join(rows) + "\n",
        encoding="utf-8",
    )
    print(
        f"[ok] TÜBİTAK final package: {ZIP_PATH.name} "
        f"({len(files)} files, {ZIP_PATH.stat().st_size / 1024 / 1024:.2f} MiB)"
    )


if __name__ == "__main__":
    main()
