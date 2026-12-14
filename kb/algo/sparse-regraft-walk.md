# Sparse regraft walk

Likelihood scores of subtree prune-and-regraft (SPR) moves from the stored messages of one sparse marginal reconstruction, without rerunning the marginal passes per move. The code is a prototype: no command calls it yet, and the native tree builder ([kb/proposals/native-parsimony-tree-builder.md](../proposals/native-parsimony-tree-builder.md)) is the intended caller. Measurements and validation against IQ-TREE: [kb/reports/2026-12-12-sparse-regraft-walk-prototype.md](../reports/2026-12-12-sparse-regraft-walk-prototype.md).

## Keyed messages

A sparse message lists explicit profiles at some sites and keys every other site to the Fitch state of the node that owns it: an implicit site carries the shared profile of the owner's state there (of its partial group, if one holds the site), and the sites where the owner's subtree has no data carry nothing ([kb/algo/ancestral.md](ancestral.md), "Sparse marginal design"). The marginal passes combine messages of neighbouring nodes only. To combine messages of nodes that are not neighbours, `fn combine_keyed()` ([packages/treetime/src/partition/marginal/sparse/attach.rs](../../packages/treetime/src/partition/marginal/sparse/attach.rs)) takes each message as a `KeyedMessage`: the message, its key, and the ranges where the message has no data. The key is a sorted list of the owner's states at the positions where the owner can differ from the node that frames the combination; at every other position the owner has the frame's state. A site is implicit only where every message keys it to the frame's state and has data; every other site is listed, with the fixed profile of each message's own key. Key entries inside the message's no-data ranges list nothing, since the message has no reference state there.

The positions where two nodes can differ are the union of `fn edge_event_ranges()` over the edges of the path between them: the Fitch substitutions and indels of each edge and the unknown ranges of its child. No node sequence is built. The walk keys a message it carries by collecting, at each edge it crosses, the owner's states at that edge's event ranges (`fn states_at()`) from the node on the owner's side, and merging them into the key it carries (`fn extend_key()`); an entry already in the key is the owner's own state and is kept. Frame states at listed positions and the state counts of groups come from `PathStates` (the root sequence plus the edge events, [kb/algo/ancestral.md](ancestral.md)), built once per call. The combination therefore costs the listed sites, not the sequence length.

## The walk

`fn regraft_scores()` ([packages/treetime/src/partition/marginal/sparse/walk.rs](../../packages/treetime/src/partition/marginal/sparse/walk.rs)) scores the insertions of the subtree below an edge `e = (p → s)` into the edges of the tree without it (`struct PrunedSite`).

- If `p` has one other child `c` and a parent `g`, pruning removes `p` and joins `g` and `c` by one edge of the summed length. The joined edge is scored at the place the subtree was pruned from, at the tree's lengths.
- If `p` has two or more other children, `p` stays. The place the subtree was pruned from is an attachment at `p`, scored as an insertion on the edge into one of the other children with the arm to `p` at length zero; when its lengths are optimised, that arm stays at zero. The walk starts at `p` with nothing coming up from the pruned side, which covers a polytomy at the root.
- Either score equals the tree log-likelihood up to the fold, and is the baseline of the walk (radius 0).
- Down from `c`, and up through `g` and from every node it passes into the other subtrees, the walk carries the message of the part of the pruned tree it has left behind, propagated along each edge, and combines it with the stored messages of the subtrees it does not enter (with the root prior where it passes the root). No message it uses contains the pruned subtree, so no marginal pass is rerun.
- At each edge it scores the insertion at the midpoint, with the subtree's pendant length kept (`fn insertion_log_lh()`).
- It stops beyond `max_radius` edges, and does not go past an edge that scores more than `drop` below the best score so far.
- The `optimize` best places are scored again at the lengths that maximise their likelihood (below), after the place the subtree was pruned from, so that a move is judged against an optimised stay.

A subtree whose parent is a root with two children is not pruned (`fn prunable()`).

Targets are edges. An attachment at an existing node is an insertion on one of its edges with the arm to the node at length zero: the optimised insertion reaches it when the solver drives that arm to its lower bound, and the `optimize` loop then collapses the zero-length edge into a polytomy.

## Partitions

The walk takes the sparse reconstructions of all partitions (`PartitionSet::Sparse`), which share the tree and its branch lengths; each has its own messages, Fitch keys, key changes and substitution model. The traversal is shared: at each node the walk combines and propagates the messages of every partition with that partition's model, and scores a place by the sum of the partitions' insertion log-likelihoods, so the radius limit and the `drop` rule act on the summed score. Rate variation between sites enters only through partitions ([kb/decisions/remove-discrete-gamma-rate-variation.md](../decisions/remove-discrete-gamma-rate-variation.md)).

`fn optimize_insertion()` builds one site table per partition and, for each arm, passes one edge contribution per partition to `fn optimal_branch_length()`, the per-edge solver that `optimize` uses on the contributions of all partitions to an edge, so an insertion length maximises the summed likelihood as a branch length in `optimize` does.

The tests run every walk check with the sites divided by codon position, positions 1 and 2 under the non-uniform GTR and position 3 under JC69 at 2.5 times the rate, against the summed sparse log-likelihood of the recomputed tree. Divided under one model, the walk gives the scores of the undivided walk within the fold accuracy, the same best places, and equal optimised likelihoods (`test_walk_over_partitions_of_one_model_equals_the_walk_over_the_whole` in `packages/treetime/src/partition/marginal/sparse/__tests__/test_attach.rs`).

`fn apply_regraft()` moves the subtree to a scored place. Below a parent with one other child, the edge into that child joins the grandparent and the child at the summed length, the edge into the parent moves to the parent end of the target edge, and the target edge hangs from the parent; no node or edge is created or removed. Below a polytomy, the parent stays and a new node splits the target edge. At radius 0 only the lengths change.

## Rounds

`fn propose_moves()` ([packages/treetime/src/partition/marginal/sparse/regraft_round.rs](../../packages/treetime/src/partition/marginal/sparse/regraft_round.rs)) walks every prunable subtree and keeps its best optimised place if it beats the optimised stay by a threshold; the predicted gain is that place's score minus the stay at the tree's lengths. `fn non_overlapping()` takes the moves by gain, skipping a move whose footprint (the path from the pruned parent to the target, the parent's neighbours and the target's ends) meets that of a chosen move or lies in its subtree. `fn apply_moves()` applies them; the next round reruns the passes. The `optimize` loop is the intended caller ([kb/proposals/likelihood-spr-refinement.md](../proposals/likelihood-spr-refinement.md), step 4).

## Insertion site table

An insertion combines three messages at the new node: the message from the rest of the tree at the parent end of the target edge, the message of the subtree below the edge at its child end, and the message of the pruned subtree. `struct KeyedSiteTable` gathers them once into a table: a row per listed site and per state of each group of unlisted sites, with each message's profile at the row (ones where it has no data) and the number of sites of the row. The log-likelihood of the insertion at any three lengths is then a dense product of the table with the three propagation matrices, plus the messages' own log-likelihoods.

`fn optimize_insertion()` maximises an insertion over its three lengths by coordinate ascent: for each arm, the propagated product of the other two rows gives, together with the arm's rows, the site coefficients of an edge (`KeyedSiteTable::arm_contribution()`), which the per-edge optimiser of `optimize` takes (`fn optimal_branch_length()`), summed over partitions ([Partitions](#partitions)). Two rounds converge: a third changes no score on rsv, dengue and lassa.

## Accuracy

Each combination of folded messages adds the error of the fold ([kb/decisions/sparse-fold-relative-tolerance.md](../decisions/sparse-fold-relative-tolerance.md)). The tests compare every walk score on two seven-leaf trees, one binary and one with an internal and a root polytomy, in seven data cases (gaps, `N` runs, subtrees without data, ambiguity codes) with the sparse log-likelihood of the recomputed regrafted tree, within $(r + 3)$ times the fold accuracy at radius $r$, and the optimised scores and applied regrafts likewise (`packages/treetime/src/partition/marginal/sparse/__tests__/test_attach.rs`).

One round on Zika86 after 15 random moves chooses 8 non-overlapping moves; their predicted gains sum to 1,425.0 log units and the recomputed tree gains 1,430.1 (`test_regraft_round_realises_the_predicted_gains_of_its_moves` in `__tests__/test_regraft_round.rs`, tolerance 0.5 % of the prediction). The difference, 0.36 %, comes from the interaction of moves that the walk scores against the same stale messages; it was not decomposed further.

## Objective

The walk optimises the topology for the sequence log-likelihood under a fixed substitution model: the model barely changes while the topology is refined, so it is fitted before the search and not during it. A search is judged by the log-likelihood differences between trees under that model, not by the clock rate or the dates of a tree dated afterwards, which depend on rooting and outliers; dating results of built trees are revisited once the search is settled.

## Open issues

Plan for a refinement driver and the remaining gaps: [kb/proposals/likelihood-spr-refinement.md](../proposals/likelihood-spr-refinement.md).


- [kb/issues/N-build-regraft-walk-refuses-subtrees-below-a-binary-root.md](../issues/N-build-regraft-walk-refuses-subtrees-below-a-binary-root.md)
- [kb/issues/N-build-regraft-rounds-rerun-the-marginal-passes.md](../issues/N-build-regraft-rounds-rerun-the-marginal-passes.md)
- [kb/issues/N-build-regraft-walk-gathers-insertion-sites-anew.md](../issues/N-build-regraft-walk-gathers-insertion-sites-anew.md)
