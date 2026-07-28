# Rigorous Validation Report

## Status: Needs revision

- Labelled variants: **26** across **23 unique residues**.
- Classes eligible for quantitative validation: **cap-folding, folding-core**.
- Classes with insufficient independent residue support: **activator-binding, catalysis, dimerization**.
- Best grouped-CV feature set: **structure_only**.
- Balanced accuracy: **1.000** (95% residue-bootstrap CI 1.000–1.000).
- Ground-truth provenance: **not independently verified**; placeholder aliases remain in the source column.

## Methodological safeguards

1. Variants at the same residue are assigned to the same fold.
2. Imputation and scaling are fitted inside each training fold.
3. The result is compared with a majority baseline and feature ablations.
4. Confidence intervals resample residue groups, not individual rows.
5. No five-class generalisation claim is made because three classes lack adequate independent support.

## Blocking issue

The perfect binary separation must not be presented as external validation. The two retained labels are strongly associated with structural regions, and some labels/references are provisional. Every mechanism label must be transcribed from a traceable table or supplement by two independent reviewers before this metric is promoted.

## Required caveat

This analysis estimates discrimination only between adequately represented mechanism classes. It does not validate pharmacochaperone response, clinical benefit, or generalisation to the three under-supported classes. Wet-lab or independent literature-held-out validation remains required.
