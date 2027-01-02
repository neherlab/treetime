# Test long-branch attraction in uniform and directed parsimony

> [!IMPORTANT]
> **Investigation required.** Determine when each scoring objective prefers a false grouping of long branches and when the builder misses a better tree under its own objective. Run this as an independent Python/NumPy playground in `dev/bench/long-branch-attraction/`. It can proceed independently of scaling work and the separate random tip-error experiment.

## Motivation

On [Lassa L/50](../../data/lassa/L/50/) (40 tips, 7,889 columns), directed initialization lost 638, 276 and 226 log units to uniform across paired seeds 1–3. These are fixed-topology GTR comparisons before likelihood SPR, using the consolidated builder at `4cf98f09c`. All three directed trees missed the same internal split of length 0.072 in the IQ-TREE fast tree, but the alternative groupings differed. In seed 1, both builders grouped OM791219 and OM735991 together. Likelihood SPR restored the local relationships shared by IQ-TREE, CMAPLE and the supplied tree.

These observations motivate the test. The true Lassa tree is unknown. Sparse taxon sampling, inaccurate rate estimates, ancestral assignments and local search could all contribute. The practical question is whether the same failure can arise on an otherwise low-diversity tree with a few isolated long branches.

## 1. Compare objectives on a known quartet

Generate the unrooted split AB|CD. Give A and C equally long pendant branches, hold B and D short, and vary the internal branch independently. Enumerate AB|CD, AC|BD (long branches together) and AD|BC. Include equal-length controls, label permutations and the unresolved star limit.

Compute the probabilities of all 256 nucleotide patterns under a specified stationary model using transition matrices and summation over internal states. Start with JC69, then vary transition bias, base composition and among-site rates. Verify normalization and symmetry. Score the same expected pattern frequencies on every candidate topology.

| Objective | Effect to isolate |
| --- | --- |
| Uniform parsimony | Classical long-branch attraction |
| Substitution penalties with a common linear change cost | Weighting mutation types alone |
| Concave branch cost with equal substitution weights | Discounting additional changes on long edges |
| Full directed profile cost | Interaction of both terms in [costs.rs](../../packages/treetime/src/build/costs.rs) |
| Joint ancestral reconstruction using exact transition probabilities | Replacing instantaneous rates with finite-time probabilities, including unchanged states |
| Marginal likelihood | Summing over ancestral states under the generating model |

Use known rates first. For directional scores specify the root, repeat over root choices and keep rooting effects separate. Fit branch lengths on each candidate for the likelihood comparisons. Report the score margin against each alternative, including ties. Use per-site limiting costs for the population calculation and check finite-length rounding separately.

**Important detail.** Enumerating three topologies removes topology search. The concave cost still couples sites through edge totals. Minimizing each pattern independently and then summing its costs does not establish the optimum. Validate the assignment solver on small exhaustive cases. Label heuristic results explicitly and avoid claiming statistical inconsistency from an unverified optimum.

## 2. Map the failure region

Plot the preferred split and score margins over long and internal branch lengths for each objective. Check for the classical parsimony failure region and recovery by correctly specified marginal likelihood away from ties. Sample finite alignments from the same distributions at several sequence lengths with paired seeds. Report the frequency of each split and ties. Compare known rates with rates estimated from an initial parsimony tree. Distinguish persistent bias from finite-sample variability.

As a follow-up, subdivide long branches by adding sampled side lineages while preserving original path lengths. Score recovery of the induced quartet on the original tips. This tests whether denser sampling helps independently of increasing alignment length.

## 3. Validate informative cases in Rust

If the playground identifies a reproducible difference, select fixtures on both sides of the boundary. Compare fixed-topology scores and ancestral assignments with [the builder](../../packages/treetime/src/build/pipeline.rs), then run ordinary placement and refinement across seeds. Separate disagreement in scoring, empirical rate estimation, ancestral refresh and topology search. Keep production defaults unchanged.

**Done when** a dated KB report links the reproducible playground, gives parameters and seeds, shows the preference maps and finite-sample results, and states which mechanism the evidence supports or leaves unresolved. Record whether a production follow-up is warranted. A negative result is sufficient.
