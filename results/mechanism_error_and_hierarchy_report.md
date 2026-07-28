# Mechanism Error and Hierarchy Audit

The direct constrained random forest achieved balanced accuracy **0.820** and macro F1 **0.836**. A biologically motivated two-stage hierarchy (catalytic versus structural, then four structural subclasses) fell to balanced accuracy **0.680** and macro F1 **0.675**. It was therefore rejected.

The direct model is retained. Its weakest classes are visible in `mechanism_class_error_summary.csv`; this negative result prevents a plausible but empirically inferior architecture from being promoted.

## Direct-model misclassifications

variant  position mechanism_expert direct_prediction   rsa  isasa  dist_activator  dist_mg  dist_dimer_interface  conservation  displacement
 p.L32R        32        catalysis      folding-core 0.004  0.000           19.12    12.46                 31.32         0.934         0.131
 p.V44A        44     folding-core         catalysis 0.014  0.000           12.19     6.97                 21.50         0.987         0.186
p.F183S       183         linker-2       cap-folding 0.042 13.284            5.97    14.38                 12.75         0.974         0.174
p.F207S       207     folding-core         catalysis 0.000  0.000           14.49     7.02                 29.02         0.987         0.095
p.G208A       208        catalysis      folding-core 0.000  0.000           12.56     5.09                 28.57         0.974         0.089
