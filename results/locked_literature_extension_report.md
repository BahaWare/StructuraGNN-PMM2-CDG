# Locked Literature-Extension Validation

The frozen forest-size probability ensemble was applied without tuning to **46 variants at 38 residue positions never used in training**. Balanced accuracy was **0.827** (95% residue-bootstrap CI 0.693-0.922), macro F1 was **0.727**, and label-permutation p was **0.00005**.

## Independence boundary

This is a genuine unseen-variant and unseen-residue test. It is not a fully independent experimental validation because the 2025 training review and the 2022 extension labels share the same structural-classification literature framework. The result measures generalization to new mapped variants, not agreement with new wet-lab mechanism assays.

## Per-class results

mechanism_expert  n  residues   recall  mean_confidence
     cap-folding  6         5 0.833333         0.616712
       catalysis  6         4 1.000000         0.704855
    dimerization  3         2 1.000000         0.860820
    folding-core 26        22 0.500000         0.590223
        linker-2  5         5 0.800000         0.731006

## Errors

variant  position mechanism_expert   predicted  confidence
p.P184T       184         linker-2 cap-folding    0.619022
p.F172V       172      cap-folding    linker-2    0.745546
 p.V52G        52     folding-core    linker-2    0.654939
 p.P69S        69     folding-core    linker-2    0.670380
 p.Y76C        76     folding-core    linker-2    0.473677
p.C192G       192     folding-core   catalysis    0.433355
p.H195R       195     folding-core    linker-2    0.627492
p.F206L       206     folding-core   catalysis    0.667308
p.F206S       206     folding-core   catalysis    0.667308
p.G214R       214     folding-core   catalysis    0.655160
p.G214S       214     folding-core   catalysis    0.655160
p.H218D       218     folding-core   catalysis    0.577503
p.H218L       218     folding-core   catalysis    0.577503
 p.F11C        11     folding-core   catalysis    0.513387
 p.K51R        51     folding-core    linker-2    0.820928
