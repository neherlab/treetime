# Tree building at scale and recovery of known trees

> Proposal, 2027-01-02. Benchmark the consolidated sparse-spr implementation against CMAPLE and IQ-TREE. Record the exact revisions and binary hashes.

How quickly does each method recover the generating tree? How much accuracy does it lose when a small fraction of sites are exceptionally variable? In particular, does discovering a hypervariable partition help on contaminated data without hurting clean data?

## Paired synthetic experiment

Start with three independent 500-tip simulations (seeds 101, 202, 303). Use 12,000 sites and relative codon-position rates of 0.5, 0.2 and 2.3, following the [earlier hard fixture](../reports/2027-01-02-adaptive-likelihood-spr-discovery.md). Reuse its generator if available. Otherwise document a new fixture, including the tree distribution, branch-length scale, substitution model, base frequencies and rate normalization. Choose a low-divergence regime and report the realized pairwise divergence and fraction of unresolved internal edges. Save the generating tree, alignment and simulation parameters.

For each tree produce exactly two matched alignments.

1. **Clean.** Simulate all sites under the baseline model.
2. **Hypervariable.** Copy the clean alignment. Select 80 columns uniformly without replacement using a separate seed. Re-simulate just those columns on the same tree from the same root states with their normal rates multiplied by 100. Keep all other columns, branch lengths, tip names and order unchanged. Do not renormalize the remaining sites.

Save the selected coordinates, original and replacement columns, RNG seeds and checksums. Verify that all unselected columns are byte-identical and that the tip sets agree. Keep the true tree and coordinates hidden from inference. This treatment models excess recurrent changes. The accelerated columns still evolve on the tree. Test independently scattered tip errors in a [separate paired experiment](../issues/N-build-profiled-validation.md).

The [previous 60-site experiment](../reports/2027-01-01-profiled-parsimony-clean-implementation-and-validation.md#33-paired-3-seed-consistency-sim_artifact--sc2_5100) provides a historical comparison. Its three builder seeds on one alignment do not estimate variation across simulated trees. Keep simulation seeds and search seeds separate.

## Methods and checkpoints

- Run the native uniform and directed builders. Add directed with automatic hypervariable discovery on **both** members of every pair. Hold ordinary partitions, rooting and refresh settings fixed across the directed comparison. Carry the discovered layout through optimization. Record any changes in membership.
- Save each initial topology, the first accepted likelihood SPR round and the final tree at convergence. Include the initial fit in elapsed time. If the first round accepts nothing, record that outcome. Preserve the production search defaults.
- Run cmaple-long with GTR and IQ-TREE with GTR on the identical alignments. Use the standard IQ-TREE search for the synthetic pilot. Label any fast search separately. Rescore all topologies with the same fixed-topology procedure.
- As a diagnostic only, rerun directed inference with the true artifact columns masked in both members of a pair. The masked alignments must be identical. Keep this oracle out of the blind ranking.

## What to measure

1. Compare nontrivial unrooted splits with the known tree. Report false positives, false negatives, precision, recall, F1 and raw Robinson–Foulds distance. Keep multifurcations unresolved. Report inferred split counts so resolving more branches cannot disguise false positives. Also report recall on true internal branches carrying at least one simulated change, if mutation histories are available.
2. For each method report the paired change in F1 and false splits from clean to contaminated. Compare that change between directed runs with and without discovery. Show all three pairs before summarizing. Expand the number of independent trees if differences are small or inconsistent.
3. Score hypervariable discovery against the injected coordinates. Report true hits out of 80, false positives elsewhere and the number flagged on clean data. A count near 80 alone does not establish correct detection.
4. Refit branch lengths on fixed topologies under a common model on the observed alignment and separately on the original clean alignment. Include the generating tree. Compare scores only within the same scoring alignment and model. Treat split recovery as the primary accuracy result.
5. Record wall time, peak RSS, time to first round, accepted moves and final stopping reason. Plot F1 against cumulative elapsed time for each condition. Include timeouts and failed runs.

## Real-data scaling

Use the [benchmark scripts](../../dev/bench/README.md) and the same input files across methods. Repeat SARS-CoV-2 at 1k, 2k, 5k, 10k, 20k and 50k, mpox at 1k, 2k, 5k and 10k, RSV at 1k and Lassa at 40, 184 and 414 tips. Use IQ-TREE on manageable sizes for validation. Compare with the [earlier scaling results](../reports/2026-12-31-parsimony-builder-scaling-and-cmaple-comparison.md).

Start with the paired 500-tip simulations and the 1k outbreak cases. Use one thread per program, isolated timings and a five-minute initial limit per run. Record partial progress separately from converged results. Keep rescoring outside inference time. After the pilot, extend the synthetic pairs to 2k and 5k tips to measure how the cost of reaching a given accuracy scales.
