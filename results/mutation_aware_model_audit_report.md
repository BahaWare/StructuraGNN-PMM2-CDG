# Mutation-aware Model Audit

Mutation identity alone performed poorly, and mutation-aware interaction terms did not improve leave-one-residue-out classification over the seven structural/evolution features. They are retained for candidate-level mechanistic interpretation rather than used to inflate the classifier.

A probability ensemble across forest sizes [50, 100, 200, 400, 800] reduced single-size instability and achieved **0.887 balanced accuracy** and **0.887 macro F1** under leave-one-residue-out validation. Across ten grouped splits, mean balanced accuracy was **0.829 +/- 0.074**. Because this ensemble was designed after sensitivity analysis, it remains post-selection internal validation.

            feature_set  logo_balanced_accuracy  logo_macro_f1
         structure_only                0.886667       0.886667
   structure_plus_delta                0.886667       0.886667
mutation_aware_physical                0.724444       0.714642
    mutation_delta_only                0.111111       0.095238
