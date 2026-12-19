# Sparse regraft walk

Likelihood scores of subtree prune-and-regraft (SPR) moves from the stored messages of one sparse marginal reconstruction, without rerunning the marginal passes per move. `treetime optimize --regraft-radius N` runs rounds of the walk as a topology step of its loop ([In the optimize loop](#in-the-optimize-loop)); the native tree builder ([kb/proposals/native-parsimony-tree-builder.md](../proposals/native-parsimony-tree-builder.md)) is meant to call the loop on the built tree. Measurements and validation against IQ-TREE: [kb/reports/2026-12-12-sparse-regraft-walk-prototype.md](../reports/2026-12-12-sparse-regraft-walk-prototype.md).

## Keyed messages

A sparse message lists explicit profiles at some sites and keys every other site to the Fitch state of the node that owns it: an implicit site carries the shared profile of the owner's state there (of its partial group, if one holds the site), and the sites where the owner's subtree has no data carry nothing ([kb/algo/ancestral.md](ancestral.md), "Sparse marginal design"). The marginal passes combine messages of neighbouring nodes only. To combine messages of nodes that are not neighbours, `fn combine_keyed()` ([packages/treetime/src/partition/marginal/sparse/attach.rs](../../packages/treetime/src/partition/marginal/sparse/attach.rs)) takes each message as a `KeyedMessage`: the message, its key, and the ranges where the message has no data. The key is a sorted list of the owner's states at the positions where the owner can differ from the node that frames the combination; at every other position the owner has the frame's state. A site is implicit only where every message keys it to the frame's state; every other site is listed, with the fixed profile of each message's own key. Key entries inside the message's no-data ranges list nothing, since the message has no reference state there.

A gap and an unknown both mean absent evidence in the topology search. At a leaf, `child_no_data` covers both. At an internal node it is the intersection of those ranges over its children. The parent combines the other children's fixed profiles over each such interval. If the Fitch node has a gap but some descendants have data, the backward pass supplies an explicit profile there.

[ProfilePath](../../packages/treetime/src/partition/marginal/sparse/path_states.rs) prepares a reference for each partition once per round. Where the Fitch state is canonical the reference agrees with it. Where a residue reappears below a missing parent, the postorder pass carries the observed letter up through the missing nodes. If informative children disagree, the first of their reference letters in alphabet order supplies a deterministic label. The variable profile retains the evidence from all children. A wholly missing subtree supplies no label and no change. Positions missing everywhere contribute no canonical count.

A preorder pass stores a root sequence, sparse changes along edges and the composition at each node. A query starts with the root counts or requested states and applies only changes touching its ranges, in root-to-node order. Deletions require no entry. The walk never splits a query into pieces by ancestor coverage. When a position changes several times, `extend_key` keeps the state from the original owner of the message. Only accepted moves require topology repair, which includes the indels and unknown ranges in `edge_event_ranges`.

[KeyedLayout](../../packages/treetime/src/partition/marginal/sparse/attach.rs) prepares explicit sites and fixed groups for insertion scoring and message combination. It reads the union of variable positions and relevant key positions. It drops key positions that agree with the frame unless a variable profile requires them. Both consumers exclude explicit sites when counting each fixed group.

The message from the rest of the tree at the parent end of an edge (`fn outside_message()`) is the edge's `msg_to_child`, which leaves out the child's no-data range, completed over that range by the parent's posterior: the parent's listed posteriors as explicit sites and the rest as the groups of `outside_at_missing`, the parent's outside groups, partial groups and default profiles that the forward pass builds for the same range. The keyed outside message therefore has data everywhere and no per-site fill. Measurements: [kb/reports/2026-12-15-regraft-walk-sites-without-data-as-ranges.md](../reports/2026-12-15-regraft-walk-sites-without-data-as-ranges.md).

## The walk

`fn regraft_scores()` ([packages/treetime/src/partition/marginal/sparse/walk.rs](../../packages/treetime/src/partition/marginal/sparse/walk.rs)) scores the insertions of the subtree below an edge `e = (p → s)` into the edges of the tree without it (`struct PrunedSite`).

- If `p` has one other child `c` and a parent `g`, pruning removes `p` and joins `g` and `c` by one edge of the summed length. The joined edge is scored at the place the subtree was pruned from, at the tree's lengths.
- If `p` has two or more other children, `p` stays. The place the subtree was pruned from is an attachment at `p`, scored as an insertion on the edge into one of the other children with the arm to `p` at length zero. This virtual arm passes the profile through unchanged. Only the pruned branch is optimised for the stay, so the choice of sibling cannot give one branch an extra optimisation step. The walk starts at `p` with nothing coming up from the pruned side, which covers a polytomy at the root.
- Either score equals the tree log-likelihood up to the fold, and is the baseline of the walk (radius 0).
- Down from `c`, and up through `g` and from every node it passes into the other subtrees, the walk carries the message of the part of the pruned tree it has left behind, propagated along each edge, and combines it with the stored messages of the subtrees it does not enter (with the root prior where it passes the root). No message it uses contains the pruned subtree, so no marginal pass is rerun.
- At each edge it scores the insertion at the midpoint, with the subtree's pendant length kept (`fn insertion_log_lh()`).
- It stops beyond `max_radius` edges, and does not go past an edge that scores more than `drop` below the best score so far.
- At a node it passes, each child edge it scores needs the combination of the message it carries with the messages of the node's other children. When more than three children are wanted, `behind_each` builds suffix products in the output slots, then walks forward with one running prefix. At each child it combines the prefix and suffix with the carried messages and replaces the suffix with the result. For $k$ wanted children out of $n$, this takes $2(n-1)+k$ combinations. The walk consumes the results in child order so that likelihood pruning sees the same sequence of scores.
- The `optimize` best places are scored again at the lengths that maximise their likelihood (below), after the place the subtree was pruned from, so that a move is judged against an optimised stay.

A subtree whose parent is a root with two children is not pruned (`fn prunable()`).

Targets are edges. An attachment at an existing node is an insertion on one of its edges with the arm to the node at length zero: the optimised insertion reaches it when the solver drives that arm to its lower bound, and the `optimize` loop then collapses the zero-length edge into a polytomy.

## The parsimony candidate filter

With `--regraft-slack K`, `parsimony_targets` first traverses the search radius using the same profile references as the likelihood walk.

- The difference list stores the pruned subtree's reference letter wherever it differs from the current node. Crossing the pruned edge upwards from an empty list gives the initial differences at its parent. The filter skips positions with no data in the pruned subtree. A gapped root can still have a reference letter when a descendant is informative.
- Crossing an edge (`cross`) updates the list in the direction of travel. A change to the subtree's letter cancels an entry. A change away from it adds one. The traversal needs no sequence reconstruction.
- A position contributes one to the attachment cost when the subtree differs from both endpoints. The two arms at a binary root form one unrooted edge, so both use its two child endpoints. This keeps an arbitrary root letter from changing which placements pass the filter. Likelihood scoring still considers the two placements separately. The cost of staying is the difference count at the original parent.
- A branch is a candidate where its cost is at most `K` above the best cost found in the radius, the pruned place included. The likelihood walk then scores only the candidate branches, and carries messages only along the paths that reach one (`Targets`: the candidate edges and the nodes on the paths to them). The `drop` limit still applies to the scores it computes.
- At a node that the filter leaves with three or fewer wanted children, the leave-one-out combinations of `fn behind_each()` take the unwanted children as one product, so a polytomy whose candidates are few costs a few combinations rather than $3k$.

The filter restricts which places get scored. Each retained place receives the same likelihood as in the unfiltered walk. The test `test_parsimony_filter_scores_the_places_within_the_slack_of_the_best` compares the retained places with costs recomputed from dense profile references across ten data cases, two site divisions, three trees and slacks 0, 1, 2 and unbounded.

See the [initial filter measurements](../reports/2026-12-15-parsimony-candidate-filter.md) and [inherited reference comparison](../reports/sparse-regraft-scoring.md).

## Partitions

The walk takes the sparse reconstructions of all partitions (`PartitionSet::Sparse`), which share the tree and its branch lengths; each has its own messages, Fitch keys, key changes and substitution model. The traversal is shared: at each node the walk combines and propagates the messages of every partition with that partition's model, and scores a place by the sum of the partitions' insertion log-likelihoods, so the radius limit and the `drop` rule act on the summed score. Rate variation between sites enters only through partitions ([kb/decisions/remove-discrete-gamma-rate-variation.md](../decisions/remove-discrete-gamma-rate-variation.md)).

The walk builds one site table per partition when it first scores a place. It retains the tables for the stay and the best places, releasing them as candidates drop out of the shortlist. For each arm, `fn optimize_insertion()` passes one edge contribution per partition to `fn optimal_branch_length()`, the per-edge solver that `optimize` uses on the contributions of all partitions to an edge, so an insertion length maximises the summed likelihood as a branch length in `optimize` does.

The tests run every walk check with the sites divided by codon position, positions 1 and 2 under the non-uniform GTR and position 3 under JC69 at 2.5 times the rate, against the summed sparse log-likelihood of the recomputed tree. Divided under one model, the walk gives the scores of the undivided walk within the fold accuracy, the same best places, and equal optimised likelihoods (`test_walk_over_partitions_of_one_model_equals_the_walk_over_the_whole` in `packages/treetime/src/partition/marginal/sparse/__tests__/test_attach.rs`).

`fn apply_regraft()` moves the subtree to a scored place. Below a parent with one other child, the edge into that child joins the grandparent and the child at the summed length, the edge into the parent moves to the parent end of the target edge, and the target edge hangs from the parent; no node or edge is created or removed. Below a polytomy, the parent stays and a new node splits the target edge. At radius 0 only the lengths change.

## Rounds

`fn propose_moves_where()` ([packages/treetime/src/partition/marginal/sparse/regraft_round.rs](../../packages/treetime/src/partition/marginal/sparse/regraft_round.rs)) walks the prunable subtrees a round is due to walk ([Which subtrees a round walks](#which-subtrees-a-round-walks)) and keeps its best optimised place if it beats the optimised stay by a threshold; the predicted gain is that place's score minus the stay at the tree's lengths. `fn non_overlapping()` takes the moves by gain, skipping a move whose footprint (the path from the pruned parent to the target, the parent's neighbours and the target's ends) meets that of a chosen move or lies in its subtree. The `optimize` loop applies them in place ([Applying a move in place](#applying-a-move-in-place)) and reruns the passes once per round ([In the optimize loop](#in-the-optimize-loop)).

### Which subtrees a round walks

A round walks every prunable subtree only when it has to. Each walk returns its **domain**: the nodes it read, that is the ends of every edge it scored, the nodes it passed toward a parsimony target, and the pruned site. `struct RegraftMemory` ([packages/treetime/src/optimize/topology/regraft.rs](../../packages/treetime/src/optimize/topology/regraft.rs)) keeps the last domain of each subtree, and after a round that moved something the next round walks only

- the subtrees whose last domain holds a node the applied moves changed (the union of the chosen moves' footprints and the nodes the moves created), or a node whose parent or children the polytomy cleanup of the iteration changed,
- the subtrees whose proposed move was dropped by the overlap check, since the move they want is still outstanding,
- and the subtrees that have never been walked.

The bet is that every other subtree scores its places from the same messages and so ranks them as it did before. This is a **heuristic and not an identity**: the iteration re-optimises every branch length, not only those near the moves, so a distant walk's scores do shift, and they shift by different amounts at different places. A subtree the round skipped can therefore hold a move that a full round would have found. Measured on `ncov/20000`, round 6 of the full schedule took 24 moves where the partial one took 23, out of 284 in the first round; on `ncov/5000` the two schedules agree move for move and end on the same tree.

A partial round that moves nothing is therefore not a convergence signal, so the loop immediately runs a full round in its place, and the regraft phase ends only when a round over **every** subtree moves nothing. A move the memory hid from one round stays available to that full round, so the schedule changes which round finds a move rather than whether it is reachable. The saving comes from the rounds in between: on `ncov/5000` at radius 8 the rounds after the first walk 600 to 3,000 subtrees instead of 7,267 ([kb/reports/2026-12-19-regraft-staleness.md](../reports/2026-12-19-regraft-staleness.md)).

The overlap check relies on each footprint being connected and containing its pruned subtree root. Once two footprints are disjoint, one can only reach into the other subtree if its own root is inside that subtree. Otherwise the connecting path would pass through the other root, contradicting disjointness. The selector therefore tracks occupied nodes, chosen subtree roots and their ancestors. Each candidate checks its footprint against the occupied nodes and its root against the recorded ancestors, then walks its own ancestor path once to detect a chosen root above it.

## Applying a move in place

`fn regraft_in_partitions()` ([packages/treetime/src/optimize/topology/regraft.rs](../../packages/treetime/src/optimize/topology/regraft.rs)) applies one move to the graph (`fn apply_regraft()`) and rewrites the Fitch observations of the sparse partitions that the move changes, from the node states before the move; no sequence is built and no partition is rebuilt.

- The nodes whose children change are the nodes of the path from the pruned parent to the target edge, the target's parent, the grandparent when the pruned parent has one other child (it loses a child edge), and the node the subtree hangs from after the move (the reused parent, or the new node that splits the target edge below a polytomy).
- States can change only where an edge of that path has an event: the union of `fn edge_event_ranges()` over the path's edges and the pruned parent's child edges. Before the move, `PathStates` gives every involved node's states there (path nodes, their children, the parent of the path's top).
- After the move, the changed internal nodes are visited children first. At each listed position a node is unknown where its children's ranges say so (`fn compute_node_ranges()`), a gap where all children with data have a gap, keeps its own old state where it had data, and otherwise takes the state of one of its children, the parent's old state if a child has it, else the most frequent. Its composition is the old composition (of the target's child, for a new node) adjusted from the old to the new states, its gaps the old gaps outside the listed positions plus the new ones, and its Fitch profiles are cleared. A new internal node can take its reference from a leaf without inheriting that leaf’s ambiguous observations.
- Each edge at a changed node gets the old substitutions and indels outside the listed positions, and those of the state differences at them (`fn state_subs()`, `fn state_indels()`); indels that touch are merged, so a deletion split at a listed position is one event again. Cached branch-length estimates of those edges are dropped.

The function returns the edges whose events it rewrote, whose lengths the loop takes over. The tests apply every move of the walk tests to the partitions and compare the passes on them with the passes on partitions rebuilt from the regrafted tree, in seven data cases (gaps, `N` runs, subtrees without data, ambiguity codes), two site divisions, and three trees (binary, internal and root polytomies, a node with five children), within twice the fold accuracy; a round of eight moves on Zika86 applied one after another gives the likelihood of the rebuilt tree (`test_regrafts_applied_to_the_partitions_give_the_likelihood_of_the_rebuilt_partitions` in `__tests__/test_attach.rs`, `__tests__/test_regraft_round.rs`).

## In the optimize loop

With `--regraft-radius N` (`TopologyOps::regraft`, `struct RegraftSettings`: `drop` 10, `optimize` 3, `min_gain` 0.1), the `optimize` loop runs in two phases (`fn run_optimize_loop()`, [packages/treetime/src/optimize/run_loop.rs](../../packages/treetime/src/optimize/run_loop.rs)):

1. **Regraft phase**, under the sequence likelihood alone (the indel term is left out). Each iteration starts with a round (`fn regraft_round_in_partitions()`) on the messages of the evaluation pass that ended the previous iteration, so the walk sees messages that match the tree's lengths: it proposes and chooses moves as in [Rounds](#rounds), applies them in place one after another, and reruns the passes once. The iteration then optimises the branch lengths and merges and hoists in polytomies as before, but does not collapse zero-length internal edges. The phase ends when an iteration changes the log-likelihood by less than the loop's tolerance, or at the iteration limit; at the limit the regrafted tree is evaluated once more, since the merges and hoists of the last iteration have no substitution estimates yet.
2. **Final phase**, with the indel term when the run includes it, on the regrafted topology: the ordinary loop without regraft rounds, merges or hoists, so it fits the branch lengths and collapses zero-length edges, followed by the collapse of short edges after the loop. Edges that carry indels but have length zero get a positive starting length first (`fn guess_initial_branch_lengths()`).

The observed sequences take precedence over the indels in the topology search: the indel term is a count of gap runs per edge, and in data that code missing stretches as gaps (ebola/362 has about 39 internal gap runs per sequence and no `N`) it rewards keeping such stretches together. Judged together with the indel term, the moves of a round on sc2/5100 gained 146 in the sequence log-likelihood and lost 145 in the indel term, and IQ-TREE confirmed the sequence gain on the fixed topologies ([kb/reports/2026-12-15-regraft-rounds-in-the-optimize-loop.md](../reports/2026-12-15-regraft-rounds-in-the-optimize-loop.md)).

Zero-length edges are not collapsed during the regraft phase because a move whose optimised arm to a node is zero becomes, after the collapse, a polytomy that merging resolves again, and the next round repeats the move: on mpox/clade-ii/2000 and sc2/5100 the loop alternated between two trees until the iteration limit.

## Insertion site table

An insertion combines three messages at the new node: the message from the rest of the tree at the parent end of the target edge, the message of the subtree below the edge at its child end, and the message of the pruned subtree. `struct KeyedSiteTable` gathers them once into a table: a row per listed site and per state of each group of unlisted sites, with each message's profile at the row (ones where it has no data) and the number of sites of the row. The log-likelihood of the insertion at any three lengths is then a dense product of the table with the three propagation matrices, plus the messages' own log-likelihoods.

`fn optimize_insertion()` maximises an insertion over its three lengths by coordinate ascent: for each arm, the propagated product of the other two rows gives, together with the arm's rows, the site coefficients of an edge (`KeyedSiteTable::arm_contribution()`), which the per-edge optimiser of `optimize` takes (`fn optimal_branch_length()`), summed over partitions ([Partitions](#partitions)). The optimiser propagates all three columns once, then refreshes only the column whose length changes. Two rounds converge: a third changes no score on rsv, dengue and lassa.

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
- [kb/issues/N-optimize-regraft-walk-dominates-a-round.md](../issues/N-optimize-regraft-walk-dominates-a-round.md)
