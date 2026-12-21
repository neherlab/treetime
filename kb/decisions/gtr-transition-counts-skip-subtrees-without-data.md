# Transition counts leave out edges into subtrees without data

This document describes an intentional deviation from v0 in the transition counts that GTR inference, GTR refinement and mugration fit to. At a site where the child's subtree of an edge has no data, v1 adds nothing for that edge: no expected substitutions and no dwell time. v0 counts every site of every edge.

## Reason

An edge into a subtree without data at a site gives the likelihood no information there: the likelihood of the child's subtree is the same for every child state, so the edge contributes $\sum_j P_{ij}(t) \cdot 1 = 1$ for every parent state $i$, whatever the rates and the branch length. A subtree without data at a site sends a flat message, so the joint distribution of the edge's ends there is the parent posterior propagated along the edge under the current model. It adds about `t * Q_ij * p_i` expected substitutions and `t * p_i` dwell time: their ratio is the current rate, so these sites carry no information about the rates, but they enter the fit as pseudo-data that pull the next estimate toward the model the counts were made with. A single fit from JC69, as `infer` makes it, keeps its rates closer to 1 than the data say. More generally, no mutation is expected in a subtree without data, and none is counted there; the node states there are the ancestor's (see [kb/algo/ancestral.md](../algo/ancestral.md), "Outside posterior at no-data sites").

This argument shows only that the left-out edges carry no evidence. It does not show that every estimated rate comes closer to its true value, or that each intermediate fit is the same for every root position.

When no edge with an observed state below it remains and the pseudo-count is zero, the counts give no evidence about the rates, and the fit stops with an error that says so. With a positive pseudo-count, the fit returns the model of the pseudo-counts alone.

## Implementation

The backward pass intersects the children's unobserved ranges. A missing nucleotide or trait contributes no evidence. A balanced set of observed states can also give a flat likelihood, so the likelihood vector alone cannot identify missing observations.

- [Sparse counting](../../packages/treetime/src/partition/marginal/sparse/transition_counts.rs) and branch optimization share the [edge profile visitor](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs). It visits explicit sites and fixed profile pairs with their multiplicities. The counted sites plus the child's unobserved ranges must cover the partition.
- [Dense and discrete counting](../../packages/treetime/src/partition/marginal/shared/data.rs) uses observation coverage recorded before the forward pass resolves indels.
- A globally unobserved position retains its equilibrium posterior for reconstruction. It contributes no root count, even when the prior is nonuniform.

## Measured effect

The golden-master capture scripts of dense GTR inference and of mugration apply the same rule to v0's computation (`gm_infer_gtr_dense_capture`, `gm_mugration_capture`), and v1 matches them at the tests' tolerances. The scripts take the coverage from the leaf observations, as v1 does, and not from the shape of the subtree message. Each captured case records how many edge sites (`unobserved_edge_sites`, `unobserved_edges`) the rule leaves out. A case with zero keeps v0's own transition counts, so it stays an unmodified v0 comparison. The cases with a nonzero count compare v1 with the adjusted counts: they show that v1 applies the rule as the adjusted v0 computation does, but they are no independent evidence for the rule. The independent checks are an exhaustive enumeration of the node states of a small trait tree (`test_transition_counts.rs` in `packages/treetime/src/partition/marginal/discrete/__tests__/`), which takes the coverage from the leaf observations and includes an observed clade with a flat likelihood, and the dwell times of a nucleotide tree with such a clade (`test_observation_coverage_is_independent_of_the_posterior`), whose total must equal the lengths of the edges with data below them, summed over the sites.

Against v0 without the rule, the inferred W changes by up to 0.30 on `lassa_L_50` and by 0.05 to 0.07 on dengue, ebola, mpox and rsv. On tb, where one leaf has one `N`, W changes by 3e-8. Flu has no sites without data in a subtree and is unchanged. The mugration confidences of the zika cases with missing traits change by up to 3e-4. The cases without missing traits are unchanged.

The marginal counts feed the trait model fits of `mugration` and the sequence model updates between `timetree` rounds, so these outputs change accordingly. `ancestral` and `optimize` fit their initial model from Fitch counts, and the rule does not affect them.
