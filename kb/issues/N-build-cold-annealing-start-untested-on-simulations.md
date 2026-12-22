# Random tie-breaking among equal placements is untested on simulated data

Cold annealing before fixed refinement gave the lowest Fitch scores among the prototype schedules tested on `sc2/4500` and `mpox/clade-ii/2000`. The prototype perturbs placement costs at low temperature ($T = 0.1$ to 0.3), so a more costly placement can win even when there is no tie. The production builder has no such step ([kb/proposals/native-parsimony-tree-builder.md](../proposals/native-parsimony-tree-builder.md), design axis B3d).

> [!IMPORTANT]
> **Investigation required.** Compare the topology error (splits against the true tree) and the dating error of greedy refinement and refinement after cold annealing on simulated alignments with known trees (`treetime-simulation`) before the annealing becomes a default or a preset.
