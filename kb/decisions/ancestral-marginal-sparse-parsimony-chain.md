# Keep the parsimony reference separate from inferred sequences

This document records two correctness fixes in the v1 sparse marginal ancestral reconstruction and the representation choice that resolves both. They affect internal-node sequences emitted by `treetime ancestral --method-anc=marginal` and `treetime timetree` under the default sparse backend. Posteriors, log-likelihoods, and the dense backend are unchanged.

This is the internal-node counterpart of the tip corruption recorded in [Marginal Tip Reconstruction and Missing-Data Imputation](ancestral-marginal-tip-reconstruction-and-imputation.md). Both come from the same source - reconstructing a node by chaining off its parent - but the tip fix removed leaves from the chain and left the internal-node case in place.

## Background

The [sparse representation](sequence-representation-dense-sparse.md) gives each site a parsimony reference and a probability profile. The profile may be explicit or shared with sites that have the same reference and child factors. The [relative folding rule](sparse-fold-relative-tolerance.md) controls when a shared vector can represent a site.

Reconstruction used to rebuild each node's sequence by cloning the parent's _reconstructed_ sequence, applying the parsimony substitutions and indels on the edge, and overwriting the positions the node still held in `profile.variable`. Positions absent from `variable` were taken from the parent unchanged.

## Problem: a deviating state propagates through a whole clade

The chain assumed the parent's own state equals its parsimony reference state. Marginal reconstruction is free to disagree with parsimony and does so systematically around near-zero branch lengths: a tip on a zero-length branch is nearly conclusive evidence about its parent, so the maximum-likelihood explanation is that the parent already carried the tip's state, while parsimony places the substitution on the tip branch.

At such a node the reconstruction correctly wrote the deviating state, because the position was still in its `profile.variable`. But every descendant that had resolved the position inherited that state instead of its own. One node's legitimate state change became a subtree-wide one, and the deeper and more conserved the clade, the more nodes it flipped - resolving a position out of `variable` is exactly what a deep, conserved clade does.

### Worked example

On a 676-tip SARS-CoV-2 subtree with a 1000-column alignment starting at genome position 22000, position 928 holds `C` in 674 tips and `T` in two (`JN.1.11`, `JN.1.11.2`). Tip `JN.1.11` hangs off `NODE_0000080` on a zero-length branch. Fitch places the single `C928T` on that tip branch, but the near-zero branch makes `T` at the parent more likely than a mutation: the true posterior at `NODE_0000080` is `C = 0.4680 / T = 0.5320`.

The sparse backend computed that posterior exactly - verified against an independent Felsenstein implementation and against the dense backend, all three agreeing to every printed digit. `NODE_0000080` and `NODE_0000081` are genuinely `T`. The clade below them is all-`C` with upward evidence of order `1e-32`, so its nodes resolved position 928 out of `variable` and inherited `T` from above. The run emitted 194 internal `T` where only 2 are correct.

### Why it looked length-dependent

The apparent dependence on alignment length is indirect. The default `--model infer` estimates the GTR from the data, so adding alignment columns shifts the rate matrix, which moves a near-tied posterior across the 50/50 line. On this dataset the flip is caused by a single column: truncating to 985 columns reconstructs position 928 correctly, and adding column 986 (itself a `C`/`T` polymorphism) flips `NODE_0000080` and with it the whole clade. `--model jc69` never flips it. Longer alignments make the flip more likely and can move it higher in the tree, where the corrupted clade is larger.

Zero-length branches are clamped to `MIN_BRANCH_LENGTH_FRACTION / seq_length` (`packages/treetime/src/constants.rs:7`, `packages/treetime/src/hacks/fix_branch_length.rs`), so the evidence a zero-branch tip contributes about its parent grows with alignment length. That affects both backends identically and is not part of this fix, but it is what makes these near-tied parent states common enough to matter.

## Problem: inherited deletions were overwritten

The same routine re-applied deletions _last_, to stop a posterior from resurrecting a residue at a deleted site - but only the deletions recorded on the node's own parent edge. A node whose gap was inherited from further up carries no indel on its own edge, so nothing masked the position again and the posterior's residue stood.

On `data/sc2/5100` position 28369 (4332 of 5100 tips deleted), the old reconstruction emitted `A` at 5014 internal nodes. Dense reports 4555 gaps and 544 `A`. At position 23009 it emitted `A` at 864 nodes that dense reports as gaps. Both are now fixed.

Parsimony reconstruction and `--representation dense` were never affected by either defect: neither chains a node's sequence off its parent this way.

## Decision

Keep the Fitch history independent of posterior estimates. The original fix stored a parsimony sequence at each node. The current sparse marginal partition stores one root sequence and the Fitch edits on the edges. [PathStates](../../packages/treetime/src/partition/marginal/sparse/path_states.rs) supplies reference letters during inference. [Fitch replay](../../packages/treetime/src/partition/marginal/sparse/sequences.rs) reconstructs a requested sequence.

A site can leave the explicit list while its shared profile still favours a letter different from the reference. [Reconstruction](../../packages/treetime/src/partition/marginal/sparse/reconstruct.rs) combines explicit calls with the fixed-profile corrections in `SparseNodeState::map_changes`. Neither changes the Fitch composition.

When a child has data, compare its inferred state with its parent's inferred state. If the parent favours T and the child returns to the shared C profile, the resolved history must include the change back to C even if the Fitch edge has no substitution. Where the child subtree has no data, inherit the resolved parent residue wherever present. Preserve inherited deletions until an insertion restores a residue. An imputed tip follows the same rule: an unknown tip site under a deletion stays a gap, and only a column without data in the whole tree takes the most likely root state. Outside posteriors in a subtree without data keep the letters of the node above it, so a posterior query below a deletion reads the profile of the letter that the deletion removed.

[Sequence output](../algo/ancestral.md#sparse-derivation) can copy the resolved parent and apply the resolved edge edits. The original bug arose from applying Fitch edits to a resolved parent. Keep each root with its own set of edits. Restore leaf observations according to the imputation options at output. Posterior draws follow the sampling path.

## Numerical impact of the original fix

Internal-node sequences change at two classes of position: where an ancestor's most likely state deviates from parsimony and the node itself resolved the position, and where a node inherited a deletion. The corrected edge substitutions reconstruct each child from its resolved parent. Posteriors, the marginal log-likelihood, the inferred GTR, tip sequences, and the dense backend are unchanged.

At the time of the fix, sparse and dense agreed byte-for-byte on the 676-tip dataset at 1000, 1500, 3000, and the full 29903 columns (950 nodes each). On `data/sc2/5100` the two backends place every gap and unknown character at the same positions since [kb/decisions/ancestral-dense-gap-rule-observed-leaf-gaps.md](ancestral-dense-gap-rule-observed-leaf-gaps.md); the remaining differences in reconstructed residues are tracked in [kb/issues/H-ancestral-sparse-dense-internal-residues-diverge.md](../issues/H-ancestral-sparse-dense-internal-residues-diverge.md).

## Test coverage

`test_marginal_map_deviation_does_not_leak_into_subtree` (`packages/treetime/src/ancestral/__tests__/test_marginal_map_deviation.rs`) builds an 8-taxon tree reproducing the first defect in miniature: a single `T` tip on a zero-length branch drives its parent's argmax to `T` at `P ~ 0.99`, while a tight bundle of `C` tips below keeps every node in that clade at `C` with `P > 1 - EPS`, so all of them resolve the position out of `variable`. It asserts the deviation stays on the node that owns it and that the whole reconstruction matches dense.

`test_marginal_map_deviation_keeps_inherited_deletions` guards the second defect's invariant but does **not** reproduce it: on that topology the deleted clade's nodes carry no posterior at the position, so it passes on the pre-parsimony-chain reconstruction too. A faithful regression test needs a node that is `non_char` at a position its own upward message still reports as variable, as at the `data/sc2/5100` positions above. This is outstanding.

`test_resolved_history_missing_tip_inherits_a_parent_deletion` (`packages/treetime/src/partition/marginal/sparse/__tests__/test_resolved_history.rs`) checks that an imputed tip keeps a deletion of its parent, and the `n_under_deletion` case of `test_missing_data_sparse_leaf_posteriors_at_n_sites_match_dense` checks the posterior of that tip site against dense.
