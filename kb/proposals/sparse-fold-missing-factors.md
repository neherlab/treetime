# Fold the missing-data factors of group specs

## Problem

At a site where some children have no data, the combined message of a node multiplies only the messages of the children with data. The site has no evidence of variation, but the profile of its state, and its log-likelihood term, depend on which children have data there. The backward and forward passes therefore split the sites of each state into group specs, one per pattern of children without data or with their own partial group (`fn group_specs()` in [`packages/treetime/src/partition/marginal/sparse/message.rs`](../../packages/treetime/src/partition/marginal/sparse/message.rs)). A spec stores a group only if one of its profiles differs from the shared profile of its state beyond the fold tolerance (`is_close_profile`, [kb/decisions/sparse-fold-relative-tolerance.md](../decisions/sparse-fold-relative-tolerance.md)); every spec still adds its own log-likelihood term.

The number of specs grows with the number of children and with the number of distinct missing ranges among them. On the tree built from `mpox/clade-ii/2000` (`--build-tree --tree-builder native-parsimony --seed 1`) the root is a polytomy of 292 children:

| Quantity at the root, one backward pass | Value |
| --------------------------------------- | ----- |
| Elementary intervals between range bounds | 22,883 |
| Specs                                   | 10,359 |
| Specs whose children only lack data     | 878 |
| Specs that keep a group                 | 0 |
| Sites in specs                          | 160,601 |
| Log-likelihood of the specs against the shared profiles | 20.4 |
| `fn group_specs()`                      | 0.14 s (3 s before the factors were listed sparsely) |
| `fn combine_messages()`                 | 0.37 s |

So every spec at the root exists only for its log-likelihood term; none changes a stored profile. Internal nodes with 20 to 60 children have 1,000 to 2,300 specs, of which 5 to 22 keep a group.

## Options

**A. Additive correction per child.** For a spec that keeps no group, replace its log-likelihood term by the shared term plus, for each child without data in the spec, the change of the shared log normalisation when that one child's factor is removed. The log-likelihood of all such sites becomes a sum over children of (sites of each state in the child's missing ranges) × (its correction for that state), linear in the children and without enumerating patterns. Writing each profile relative to its value at the site's state, the corrections of single children are exact to first order in the ratios of the other states, and the error of adding them is of the order of products of these ratios. It is therefore small where every profile is within the fold tolerance of the shared one, which is the condition under which the spec keeps no group; the bound has to be checked numerically, against the exact terms of the specs, on the built mpox tree and on a diverse dataset. Group factors of specs that keep no group fold the same way, with the change from the child's default profile to its group profile.

**B. Drop factors below the tolerance.** Treat a child without data as having its default profile wherever its correction is below the fold tolerance. Simpler than A, but biased by the dropped corrections, and the bias adds up over the missing sites of a child.

**C. Merge specs with close profiles.** Merge specs whose profiles are within the tolerance of each other, with one log normalisation per merged spec. Bounds the number of specs by the profile resolution, not by the patterns, but still enumerates the patterns to build them.

A is the recommended direction: it removes the enumeration, and its error is controlled by the same tolerance that decides whether a group is kept.

## Consequences

- The sparse log-likelihood no longer equals the dense one to the fold accuracy alone: the sparse-against-dense tests (`test_missing_data.rs`, `test_root_polytomy.rs`, the walk tests of `test_attach.rs`) need tolerances that include the correction error, matched to the data ([kb/decisions/sparse-fold-relative-tolerance.md](../decisions/sparse-fold-relative-tolerance.md)).
- The regraft walk relies on errors that cancel between the places it compares; the additive correction is local to a node, and the same at every place that does not change the node's children, so it should cancel in the same way. To be checked by the predicted-against-realised test ([kb/issues/M-build-regraft-walk-predicted-gains-unchecked-against-realised.md](../issues/M-build-regraft-walk-predicted-gains-unchecked-against-realised.md)).
- The forward pass (`fn group_specs()` with two messages) is not affected in cost; the attachment site tables (`fn keyed_specs()` in `attach.rs`) use the same specs and would take the folded terms.

## Acceptance

- The root of the built `mpox/clade-ii/2000` tree combines without enumerating specs that keep no group, and its log-likelihood differs from the exact one by less than the fold accuracy times the number of sites in such specs.
- Sparse and dense log-likelihoods agree within the matched tolerance on `test_missing_data.rs` and `test_root_polytomy.rs`; the walk tests pass.
