# The dating accuracy of the tree-building methods rests on one seed and no simulations

The table of dating accuracy in [kb/decisions/tree-building-methods.md](../decisions/tree-building-methods.md), which the user guide summarizes as guidance for the choice of a method, comes from one build per method and dataset with seed 1, except `iqtree` on `sc2/5100` (median of seeds 1 to 3). On `sc2/5100`, one IQ-TREE seed in three gives a third of the clock rate ([M-build-iqtree-sc2-tree-gives-low-clock-rate.md](M-build-iqtree-sc2-tree-gives-low-clock-rate.md)), so one build can misrepresent a method. The errors are measured against the dating of the reference tree, which is itself an estimate, and several reference trees are IQ-TREE trees.

> [!IMPORTANT]
> **Investigation required.** Repeat the table with seeds 1 to 3 per method and the median per cell, and add simulated datasets with a known clock rate and root date.

## Protocol of the real-data table

Each dataset is built with each method through `treetime build --tree-builder <method> --seed <seed> -j 8`, then dated with `treetime timetree --config data/<dataset>/timetree.yaml --tree <built tree>`. The reference tree `tree.nwk` gets the branch lengths of `treetime optimize --no-merge-shared-mutations --no-hoist-reversions --no-indels` before its dating, so that the errors compare topologies. Give each built tree the same `treetime optimize` step. Verify the indel setting of the historical benchmark before comparing results: [M-build-iqtree-sc2-tree-gives-low-clock-rate.md](M-build-iqtree-sc2-tree-gives-low-clock-rate.md) reports a development build with the indel term enabled. The dating with the branch lengths of the build is a separate measurement, outside of this seed study. Measures: absolute relative clock-rate error and absolute root-date error against the dated reference; a build or dating that fails or runs longer than 30 minutes is recorded as such.

## Protocol of the simulations

- Datasets: the 400-tip grid of the earlier builder benchmark, mutation rates 0.001, 0.003, 0.01, and 0.03 per site and year, equal rates and gamma rate variation with shape 0.3, clean and "messy" (missing data) alignments, replicates 1 to 3. The `simulate_dataset` example program generated them; it exists at commit `35ef4bf88` and no longer on the main line, so build it from that commit in a separate worktree, then prepare each dataset from `tips.fasta`, `tree.nwk` (branch durations) and the reported substitution count in the layout of `data/<dataset>/` with the truth (root date 2000.0, realized clock rate) in a `truth.tsv`. The example does not write the metadata or `truth.tsv`. Verify the benchmark conversion from durations and counts before comparing estimates
- Methods: the five in the table, `iqtree` with preset `fast`, seeds 1 to 3, then `treetime timetree` with the dataset's `timetree.yaml` on the built tree
- Measures: absolute relative clock-rate error and absolute root-date error against the truth, the median over the seeds; wall time and peak memory
