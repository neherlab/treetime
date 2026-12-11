# Sparse forward messages disagree with the root likelihood on gapped data

> [!IMPORTANT]
> **Investigation required.** The deviations were measured with debug code in `build/likelihood.rs` that is not committed. Before a fix, commit a test that checks the identity below at every node of a small tree with gaps and unknown leaves, against the dense backend as the oracle.

## Summary

For a correct marginal reconstruction, combining the outside message at a node with the subtree messages of its children gives the full-tree likelihood at every node. In the sparse backend this holds on data without gaps and fails on data with gaps, deletions, and unknown stretches. The node log-likelihoods differ from the root log-likelihood by up to:

| Dataset | Max \|node log_lh − tree log_lh\| |
| --- | --- |
| `flu/h3n2/500` | 0.002 |
| `rsv/a/2000` | 50 |
| `dengue/2000` | 583 |

The node value was computed as `combine_messages()` of `forward[e].msg_to_child` for the parent edge and `backward[c].msg_from_child` for each child edge. The tree value is the root log-likelihood of the same `PartitionMarginalSparse` after `marginal_update()`, with GTR and `IndelPolicy::Exclude`. The deviation grows with the number of gapped and unknown positions in the dataset.

## Effect

Any consumer of the forward messages takes the wrong likelihood: branch-length optimization uses the messages at the two ends of each edge, and so would a likelihood placement or SPR search. The likelihood SPR of the tree-builder prototype (`packages/treetime/src/build/likelihood.rs` at commit `35ef4bf88`; the production builder has no likelihood refinement) worked around this with a constant shift per edge and per node, so that each local value matches the root value at the current topology. With the shifts, the reattachment error is 6 to 8 log units on rsv and dengue and 27 to 32 on Lassa; on flu it is 1e-12. That error is larger than the average predicted gain of a move, so the search could not rank moves reliably on gapped data.

## Suspected cause

Two mechanisms are likely:

- The backward pass masks the non-character positions of a child (gap or unknown), through `fill_missing_references()`. The forward pass may treat those positions differently, so the two directions disagree on which sites carry information on an edge.
- Resolved sites are dropped from the variable set: in the forward pass once their peak exceeds `1 - POSTERIOR_FOLD_EPS` (1e-4), in the backward pass once it exceeds `1 - LIKELIHOOD_FOLD_EPS` (1e-15). This makes the combine step non-associative, but by an amount that does not explain deviations of hundreds of log units.

A four-taxon case in which the sparse marginal likelihood depended on the branch length of a leaf without data showed the same signature. That defect is fixed, so the disagreement on gapped data needs a new measurement on the current code.

## Measurement on the current sparse passes

The sparse passes now leave child subtrees without data out of the backward messages, and keep outside messages at sites without data only for imputation. The likelihood SPR of the prototype combines the messages under the earlier rules: it masks the non-character positions of each message itself and calibrates with one shift per edge. The likely consequence, measured with one round of `build_tree ... spr=10 spr_slack=all refresh rebuild=3 ml=1 ml_classes=false seed=1` on `ebola/362` (gaps and `N` in the alignment), on the same parsimony tree:

| Measure | Before the change of the sparse passes | After |
| --- | --- | --- |
| Fitted log-likelihood, one partition | −36,026.1 | −36,135.0 |
| Largest reattachment error | 7e-12 | 61 |
| Moves predicted to improve the tree | 21 | 126 |
| Result of the round | kept | reverted |
| Time | 3 s | 101 s |

On `zika/86`, which has no gaps or `N`, both versions give the same likelihood, reattachment error, and tree. A likelihood refinement built on that prototype must first combine the messages under the rules of the current passes, and the identity of the summary must be checked against the dense backend.

## Related

- [Sparse marginal cavity compression unverified](N-sparse-marginal-cavity-compression-unverified.md)
