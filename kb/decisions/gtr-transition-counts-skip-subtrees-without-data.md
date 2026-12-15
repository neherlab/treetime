# Transition counts leave out edges into subtrees without data

This document describes an intentional deviation from v0 in the transition counts that GTR inference, GTR refinement and mugration fit to. At a site where the child's subtree of an edge has no data, v1 adds nothing for that edge: no expected substitutions and no dwell time. v0 counts every site of every edge.

## Reason

A subtree without data at a site sends a flat message, so the joint distribution of the edge's ends there is the parent posterior propagated along the edge under the current model. It adds about `t * Q_ij * p_i` expected substitutions and `t * p_i` dwell time: their ratio is the current rate, so these sites carry no information about the rates, but they enter the fit as pseudo-data that pull the next estimate toward the model the counts were made with. A single fit from JC69, as `infer` makes it, keeps its rates closer to 1 than the data say. More generally, no mutation is expected in a subtree without data, and none is counted there; the node states there are the ancestor's (see [kb/algo/ancestral.md](../algo/ancestral.md), "Outside posterior at no-data sites").

## Implementation

- Sparse (`struct EdgeSites` in [packages/treetime/src/partition/marginal/sparse/transition_counts.rs](../../packages/treetime/src/partition/marginal/sparse/transition_counts.rs)): the sites of the edge's `child_no_data` add nothing; they still count toward the coverage check of the edge.
- Dense and discrete (`fn get_branch_mutation_matrix()` in [packages/treetime/src/gtr/infer_gtr/common.rs](../../packages/treetime/src/gtr/infer_gtr/common.rs)): a site whose message from the child is flat (every entry within a relative 1e-10 of the smallest, which is positive) has a zero joint distribution. A leaf `N`, a gap and a missing trait give flat messages, and so does an internal node whose children all have no data.

## Measured effect

The golden-master capture scripts of dense GTR inference and of mugration apply the same rule to v0's computation (`gm_infer_gtr_dense_capture`, `gm_mugration_capture`), and v1 matches them at the tests' tolerances. Against v0 without the rule, the inferred W changes by up to 0.30 on `lassa_L_50` and by 0.05 to 0.07 on dengue, ebola, mpox and rsv; flu and tb, which have no sites without data in a subtree, are unchanged. The mugration confidences of the zika cases with missing traits change by up to 3e-4; the cases without missing traits are unchanged. `ancestral` outputs of the sparse path with an inferred model change accordingly.
