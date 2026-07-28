# External Dynamics Triangulation

## Result

The frozen Dynamicasome deposit contained **1,454 rows and 1,453 unique
variants**; `p.A108E` was duplicated exactly. All ten MD feature columns were
complete. Coverage was **35/35 training variants** and **45/46 locked
unseen-residue variants** (`p.V43M` was absent).

Without hyperparameter search, a class-balanced multinomial logistic model
trained on the 35 mechanism-labelled variants achieved **0.115 balanced
accuracy** and **0.122 macro F1** on the external-feature locked panel
(one-sided label-permutation p=0.8808).

## Interpretation

This negative result is retained. Ten global summaries from 10-ns simulations
do not encode the five local mechanism classes well enough to transfer across
unseen residues. It supports keeping local structural geometry as the primary
mechanism representation and prevents an unsupported claim that adding MD
features automatically improves the model.

Both locked candidates (`p.D12H`, `p.I220V`) are labelled `Unknown` in the
deposited source table, so the catalogue does not independently resolve their
clinical status.

## Scope boundary

Dynamicasome was designed for pathogenicity prediction. This audit tests
mechanism-class transfer only; it is not an independent experiment and does not
invalidate the catalogue's stated pathogenicity endpoint.
