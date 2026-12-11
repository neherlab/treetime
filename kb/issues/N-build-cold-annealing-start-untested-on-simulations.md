# Random tie-breaking among equal placements is untested on simulated data

Breaking ties among equally parsimonious placements at random for a few rounds ("cold annealing", $T \approx 0.1$ to 0.3) before the fixed refinement gave the best prototype results on `sc2/4500` and `mpox/clade-ii/2000`. The production builder has no such step ([kb/proposals/native-parsimony-tree-builder.md](../proposals/native-parsimony-tree-builder.md), design axis B3d).

> [!IMPORTANT]
> **Investigation required.** Compare the topology error (splits against the true tree) and the dating error of both schedules on simulated alignments with known trees (`treetime-simulation`) before the annealing becomes a default or a preset.
