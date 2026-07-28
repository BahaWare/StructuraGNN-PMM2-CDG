# Prospective PMM2 Candidate Panel

## Concrete output

The traceable mechanism model was extended to all **96 ClinVar missense variants** using residue-level structural features. Predictions are released only when all three safeguards pass:

1. confidence >= 0.308, selected from leave-one-residue-out predictions;
2. a singleton 90% marginal conformal prediction set;
3. structural nearest-neighbor distance within the training-domain threshold.

At this threshold, internal leave-one-residue-out selective accuracy was **88.6%** at **100.0% coverage**. After excluding all 79 residue positions already mapped in Briso-Montiano et al. 2022 Figure 5, the locked panel contains **2 genuinely unmapped mechanism candidates**.

## Highest-ranked locked hypotheses

| locked_rank | variant | curated_clinical_status | mechanism_prediction | confidence | conformal_set | nearest_training_distance | conformational_amenability_percentile | clinical_evidence | evidence_reference | recommended_experiment |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | p.D12H | pathogenic (published case report) | catalysis | 0.7648 | catalysis | 0.7374 | 0.4062 | reported as a novel pathogenic allele in a molecularly confirmed PMM2-CDG case | Masunaga et al. 2021; DOI 10.1507/endocrj.EJ20-0706 | baseline catalytic assay; pharmacochaperone negative comparator |
| 2 | p.I220V | likely pathogenic (single ClinVar submitter) | catalysis | 0.6931 | catalysis | 0.9776 | 0.375 | ClinVar submission reported as likely pathogenic for PMM2-CDG | NM_000303.3:c.658A>G; rs144359241 | baseline catalytic assay; pharmacochaperone negative comparator |

## Structural rationale

- **p.D12H:** buried residue (RSA 0.000), 1.84 A from Mg, conservation 0.945, apo-bound displacement 0.225 A. Prediction: **catalysis** at confidence 0.765.
- **p.I220V:** buried residue (RSA 0.000), 3.89 A from Mg, conservation 0.915, apo-bound displacement 0.191 A. Prediction: **catalysis** at confidence 0.693.

## Locked falsification experiment

Express WT, p.D12H, and p.I220V under identical conditions. Measure soluble fraction, oligomeric state, thermal stability, and baseline phosphomannomutase activity in at least three independent biological replicates. Include p.T18S/G208A as catalytic-mechanism comparators and p.D65Y/P113L as stabilizable folding/dimerization comparators. Then expose all proteins/cells to the same pre-specified Compound VIII condition. The catalysis hypothesis is supported if the candidates show disproportionately low catalytic activity relative to soluble protein/stability and fail to recover activity to the same degree as the stabilizable controls. Contradictory results must be retained.

## Scientific conclusion

The project now produces falsifiable variant-level outputs: a predicted molecular mechanism, an uncertainty/abstention decision, and a mechanism-matched validation experiment. These are prospective research hypotheses and must not be interpreted as clinical treatment recommendations.
