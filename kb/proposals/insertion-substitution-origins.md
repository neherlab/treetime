# Insertions start independent substitution histories

See the [scientific decision](../decisions/ancestral-insertion-origins.md) and [sampling limitation](../decisions/ancestral-inherit-unsupported-calls.md).

## Scope and motivation

Condition marginal sequence likelihoods on the resolved Fitch indel history. At one alignment position the nodes with sequence form a forest. A residue at the tree root and each subsequent insertion start independent components. Treat an unknown observation as missing evidence within its history. Keep the probability of the indel events separate. This choice conditions on one history and can make the likelihood sensitive to how ambiguous indels are resolved.

For example, consider `((A:0.3,(B:0.25,C:t)BC:0.2)ABC:0.25,D:0.4)root` with observations `-`, `-`, `A`, `G` respectively at the middle site of three-base sequences. Fitch places a deletion above ABC and an insertion leading to C. Propagating substitution messages through the gap links C and D through a path of length t + 0.85. Under the proposed model their likelihood is π_A π_G for every t. The [coverage review](https://github.com/neherlab/treetime/blob/5a4bec45f11e61158a9324202a6b10811ec7d8b4/kb/reports/2026-12-23-sparse-coverage-review.md) describes the previous behaviour. This is a scientific change to the assumption behind [coverage option A](https://github.com/neherlab/treetime/blob/5a4bec45f11e61158a9324202a6b10811ec7d8b4/kb/proposals/sparse-coverage-counts-without-group-specs.md).

## Messages and accounting

Resolve presence before computing likelihoods. For a child subtree likelihood b, use the following rules independently at each site.

| Parent | Child | Factor sent to parent | Prior received at child |
| --- | --- | --- | --- |
| present | present | usual substitution propagation | evolve the parent message excluding this child |
| absent | present | constant Z = Σᵢ πᵢ bᵢ | π |
| either | absent | neutral apart from scalars from independent components below | no residue |

An insertion has transition probabilities K(child = j given parent = i) = πⱼ for every i. Its posterior is πᵢ bᵢ / Z. Include log Z once along with any log scales already accumulated in b. A constant row and a neutral row plus a log scale are equivalent. In the forward pass remove the entire backward factor before combining the prior with b. Apply the prior once at the new origin. Descendants in the same component use ordinary substitution transitions.

Branch-length objectives, mutation counts and dwell times use sites covered at both endpoints. Include each informative component origin in the equilibrium root counts under the same rule as the original root. Report indels from the resolved ranges with sequence taken from the reconstructed endpoint. Never call substitutions across gaps.

## Implementation and checks

1. Resolve dense gap ranges with the Fitch backward and forward rules before pruning. Delay filling indel sequences until posteriors are available. Keep discrete traits independent of sequence gaps.
2. Use the resolved sparse coverage and Fitch reference counts. Split shared profiles at insertion boundaries, integrating each shared row with its multiplicity and handling explicit variable sites individually. Exclude new components from the parent's product and initialize them with π on the downward pass.
3. Check the example analytically, including nonuniform frequencies and an internal insertion with several descendants. Compare dense and sparse likelihoods, posteriors, transition counts and edge coverage. Exercise unknowns, partial ranges and missing columns. Run optimization from existing reference trees.

The scope is marginal sequence inference and its branch objective. Candidate regraft scoring and alternative indel histories remain separate work.

## Reference branch validation, 23 December 2026

These measurements are from `sparse-dense-indel-handling`. See [sparse likelihood streamlining](sparse-likelihood-streamlining.md) for the port after SPR removal.

Dense and sparse marginal inference, the branch objective, Fitch initialization and marginal GTR refinement use the component model. Disabling the Poisson indel term still leaves independent substitution origins in place. The [analytic regression tests](../../packages/treetime/src/partition/marginal/__tests__/test_insertion_origins.rs) cover a tip insertion, an internal insertion and two independent insertions below a gapped root. Replacing the gaps with unknown observations in the last example restores the ordinary connected likelihood.

Sparse optimization completed on the supplied reference trees for Ebola/362, mpox/clade-ii/2000 and Lassa/L/500. For a direct comparison on Lassa/L/50, both representations started from the same reference tree and ran two branch-length iterations with the root retained, branch collapse disabled and the sparse-only topology edits disabled. With the Poisson term included, the largest absolute log-likelihood difference across the three evaluations was 3.24 × 10⁻⁹ or less. Without the term it was less than 4.52 × 10⁻¹⁰. In both comparisons the model files matched byte for byte and the largest branch-length difference was below 2.2 × 10⁻¹¹. The Newick and NEXUS files matched after removing numeric branch lengths, including all mutation annotations.
