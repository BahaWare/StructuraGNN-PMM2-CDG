# StructuraGNN — PMM2-CDG Variant Mechanism Classifier

> **TÜBİTAK 2204-A / ISEF / EUCYS** · Biology / Genetics & Biotechnology

A computational bioinformatics pipeline that classifies PMM2-CDG missense variants by structural disease mechanism using a **3D Graph Convolutional Network (GCN)** and generates pharmacochaperone prioritization hypothesis scores.

---

## What This Project Does

PMM2-CDG is a rare, life-threatening metabolic disorder caused by point mutations in the *PMM2* gene. When a clinician encounters a novel variant, it's impossible to know quickly whether it disrupts protein core folding, dimerization, or catalytic activity — information that is critical for choosing between chaperone drugs and gene therapies.

**StructuraGNN** integrates 3D structural, allosteric, and evolutionary features into a Graph Neural Network to:
1. Classify variant pathogenic mechanisms in seconds from PDB structure alone
2. Produce a **Structural Prioritization Hypothesis Score** for each variant
3. Identify prospective pharmacochaperone candidates from ClinVar

> ⚠️ **Disclaimer:** The Prioritization Hypothesis Score does not incorporate pharmacokinetics or clinical response data. It represents a structural screening hypothesis requiring wet-lab validation.

---

## Key Scientific Results

| Analysis | Result | Scope |
|---|---:|---|
| Structure-only RBF-SVM | Balanced accuracy **0.668**, Macro F1 **0.671** | 35 variants, 31 residues, 5 classes, grouped 3-fold |
| 95% group-bootstrap CI | **0.480–0.833** | Residue resampling |
| Pre-registered structure+logistic | Balanced accuracy **0.653**, **p=0.0033** | 300 residue-grouped label permutations |
| Restricted balanced Random Forest | LOGO balanced accuracy **0.820**, Macro F1 **0.836** | Post-selection internal validation |
| Locked unseen-residue test | Balanced accuracy **0.827**, Macro F1 **0.727**, **p=0.00005** | 46 variants / 38 completely new residues |
| Locked test 95% CI | **0.693–0.922** | Residue-grouped bootstrap |
| Pharmacochaperone amenability panel | **AUROC 0.844**, 95% CI **0.600–1.000**, **p=0.0368** | 18 variants, 816 exact label permutations |
| External MD negative control | Balanced accuracy **0.115**, p=0.8808 | 45/46 locked test variants |
| Historical GCN | 69.0% accuracy, Macro F1 0.45 | Exploratory / 26 labeled variants |

**Main finding:** 3D structural features carry significant mechanism signal while sequence and mutation-delta features alone perform near chance level.

---

## Prospective Candidates

Two novel variants with no prior mechanism label in the literature were flagged:

- **p.D12H → catalytic disruption** (confidence 0.765) — 1.84 Å from Mg center, top 6.8% contact-network centrality
- **p.I220V → catalytic disruption** (confidence 0.693) — 3.89 Å from Mg center, one contact-network step from catalytic D217

These are locked experimental hypotheses, not clinical recommendations. Priority validation: basal catalytic activity assay + pharmacochaperone negative control.

---

## Architecture: GCN-delta

```
ClinVar missense variants (97)
         ↓
PDB 7O1B contact graph (8Å threshold)
         ↓
Node features: RSA, iSASA, allosteric displacement,
               conservation, ligand distances (7 WT features)
         ↓
GCN layers (message passing over protein contact graph)
         ↓
Concat: GCN embedding + mutation deltas (Grantham, Δcharge, Δvolume)
         ↓
Mechanism classifier → 5 classes
         ↓
Prioritization Hypothesis Score
```

**Why GCN-delta?** Classic GCN overwrites node features when multiple variants map to the same residue (e.g. p.D65Y and p.D65G). GCN-delta stores only wild-type structural features on graph nodes; variant-specific mutation deltas are concatenated at the classifier head — each variant carries its own delta independently.

---

## The 5 Mechanism Classes

| Class | Biological Meaning | Strategy |
|---|---|---|
| `dimerization` | Homodimerization interface disruption | Allosteric chaperone (primary target) |
| `folding-core` | Buried hydrophobic core packing defect | Pharmacochaperone (PC) |
| `cap-folding` | Cap domain folding defect | Pharmacochaperone (PC) |
| `activator-binding` | G16BP allosteric pocket disruption | Activator-mimetic (epalrestat analog) |
| `catalysis` | Active site catalytic residue disruption | Gene/mRNA therapy (unrescuable) |

---

## Data Sources

| Data | Source | Script |
|---|---|---|
| 97 missense variants | NCBI ClinVar (Entrez API) | `00_fetch_clinvar_variants.py` |
| RSA, distances, secondary structure | PDB **7O1B** — Shrake-Rupley | `02_structural_features.py` |
| iSASA (interface burial) | PDB 7O1B — monomer/dimer delta | `02_structural_features.py` |
| Allosteric displacement (Å) | PDB 7O0C↔7O1B Cα alignment | `10_conformational_change.py` |
| Evolutionary conservation | MSA of 77 PMM2 orthologs (UniProt) | `97_evolutionary_conservation.py` |
| Grantham / charge / volume deltas | Biochemistry formulas (1974 matrix) | `07_biophysical_features.py` |
| 41 traceable mechanism records | Oliveira et al. 2025, DOI 10.1186/s13023-025-03669-5 | `15_build_verified_dataset.py` |
| 18-variant chaperone amenability panel | Segovia-Falquina et al. 2022, DOI 10.1002/humu.24431 | `20_pharmacochaperone_amenability_validation.py` |
| 1,454 external MD feature rows | Islam et al. 2025, DOI 10.1038/s42003-025-08334-y | `27_external_dynamics_triangulation.py` |

---

## Quick Start

```bash
# 1. Install dependencies
pip install -r requirements.txt

# 2. Run the full pipeline
python run_pipeline.py

# Start from a specific step
python run_pipeline.py --from 05

# Run only the dashboard
python run_pipeline.py --only 09
```

> **Note:** PDB structures (7O1B, 7O0C) are downloaded automatically. Internet required for ClinVar/PDB steps.

### Google Colab

Upload the project to Drive and open `PMM2_CDG_pipeline_colab.ipynb` — then **Runtime → Run All**.

---

## Project Structure

```
StructuraGNN-PMM2-CDG/
├── README.md
├── requirements.txt
├── .gitignore
├── run_pipeline.py              ← Single-command pipeline runner
├── PMM2_CDG_pipeline_colab.ipynb
│
├── data/                        # Raw and processed CSV tables
│   ├── pmm2_clinvar_missense.csv         (97 ClinVar variants)
│   ├── pmm2_variants_with_features.csv   (242 residues, 10 features)
│   ├── pmm2_mechanisms_verified_2025.csv (41 traceable records)
│   └── ...
│
├── scripts/                     # Numbered pipeline steps (00–30, 97, 99)
│   ├── 00_fetch_clinvar_variants.py
│   ├── 02_structural_features.py
│   ├── 05_gnn_mechanism_classifier.py   ← GCN-delta architecture
│   ├── 06_rescuability_map.py           ← Prioritization Hypothesis Score
│   ├── 09_generate_dashboard.py         ← TR/EN interactive dashboard
│   ├── 16_verified_modeling.py          ← Grouped CV, ablation, bootstrap
│   ├── 28_final_scientific_audit.py     ← 11/11 integrity checks
│   └── ...
│
├── results/                     # All validation reports and CSV outputs
│   ├── final_claims_registry.csv
│   ├── gnn_classification_report.txt
│   ├── locked_literature_extension_report.md
│   ├── p_D12H_mechanism_card.md
│   ├── p_I220V_mechanism_card.md
│   └── ...
│
├── docs/
│   ├── 01_arastirma_ve_ozgunluk_analizi.md
│   └── 02_proje_protokolu_TUBITAK.md
│
└── tests/
    └── test_scientific_integrity.py
```

---

## Scientific Caveats

- **No synthetic data.** All scripts fail with a clear error if required inputs are missing.
- The **Prioritization Hypothesis Score** does not include pharmacokinetics, clinical response data, or wet-lab experiments.
- GCN evaluation is **transductive** (the same protein graph is shared across all folds).
- The Random Forest result was selected after exploratory model comparison — it is not a direct independent replacement for the SVM result.
- Training and test labels share the same structural literature framework; this is not a fully independent wet-lab validation.
- Historical GCN (69.0% accuracy) is exploratory. F1=0.00 on singleton classes (`dimerization` n=1, `catalysis` n=1) is a mathematically expected result of the sample size constraint, not an architecture failure.

---

## Citation / References

```
Briso-Montiano et al. (2022) Hum Mutat — PMM2 variant mechanism atlas
Oliveira et al. (2025) Orphanet J Rare Dis — Traceable mechanism records  
Segovia-Falquina et al. (2022) Hum Mutat — Pharmacochaperone amenability
Islam et al. (2025) Commun Biol — Dynamicasome MD feature archive
```

---

*Computational dry-lab project. All results require experimental wet-lab confirmation before clinical interpretation.*
