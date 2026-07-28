# Robust Tree Validation

## Result

A depth-constrained, class-balanced random forest using seven structure/evolution features achieved **0.820 balanced accuracy** (group-bootstrap 95% CI 0.645-0.967) and **0.836 macro F1** under leave-one-residue-out validation. Across ten shuffled residue-grouped 3-fold repetitions, mean balanced accuracy was **0.821 +/- 0.070**. A post-selection grouped permutation sensitivity test gave p=0.0050.

## Mandatory interpretation boundary

This model family was selected after an exploratory comparison on the same 35-variant dataset. LOGO prevents residue leakage but does not erase model-selection optimism. The earlier pre-specified logistic result remains the confirmatory test; this result is a stronger **post-selection internal estimate** that must be locked and replicated on newly curated labels.
