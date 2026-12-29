# Likelihood SPR refinement on the implicit representation

> [!NOTE]
> Commit `96f52259f` removed the walk and `optimize --regraft-radius`, so no likelihood refinement is available. The plan is to rebuild it on a simplified sparse representation. The measurements below are from the removed implementation.

## Goal

Refine a tree, built or given, by subtree prune-and-regraft moves that raise the sequence log-likelihood under a fixed substitution model, summed over partitions, without full node sequences: the root sequence, the Fitch substitutions of the edges and the sparse messages are the whole state. The search is judged by log-likelihood differences between trees under one model ([kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md), "Objective"). Rate variation between sites enters through partitions, not rate categories.

## Basis for the rebuild

Build the walk on [sparse directional edge messages](sparse-directional-edge-messages.md): both sides of an edge in one form, so that one operation carries a message in either direction and into unobserved subtrees.

A sampled experiment on `re-implement-spr-refinement` (report `2026-12-28-spr-search.md` in `fdd2f470d`) compared independent insertion origins with gaps treated as missing data, as this branch treats them. On mpox the summed fitted gain of the sampled moves fell from 442.90 to 1.52. That experiment cut the supplied trees; the [headroom measurement](../reports/2026-12-29-spr-headroom.md) answers the remaining question, what gain is left on a parsimony-built tree.

### Scoring a placement

An attachment splits an edge at a new vertex and hangs the pruned subtree from it. Three messages meet there, each propagated along its own length, and `fn vertex_log_lh()` ([placement.rs](../../packages/treetime/src/partition/marginal/sparse/placement.rs)) multiplies them with the prior. The states of one endpoint of the split edge are the reference of the vertex.

The messages of the neighbours of that endpoint keep the factor sides of the passes (`FactorSide::Parent`, `FactorSide::Child`). A message of a node that is not a neighbour is a `FactorSide::Remote`: its rows come with a **key**, the positions where its node and the vertex differ, as `(position, state of the vertex, state of the node)`, and with the ranges where its side has no data. `fn cross_key()` extends a key across one edge, by the changes of the edge read through deletions (`fn PathStates::edge_changes()`): its substitutions, and the sequence an insertion gains where it differs from the ancestral states of the upper end. A deletion changes nothing, so it never enters a key. A position where the two states meet again leaves the key. Every keyed position becomes an explicit site of the product, so shared rows are only ever read where the two references agree.

**A product leaves nothing out.** Where an arm has no data, the product takes it as the identity: a position that only one side has data at keeps that side's evidence, and a position that no side has data at gives the prior and no likelihood. This is not the convention of the passes, which leave out the range where the subtree below has no data and add its likelihood back from the message above (`fn unobserved_log_lh()`), with rows inherited from above over that range (`MissingRows::within()`). Both give the same likelihood, but only the first gives a message that is right whichever side the walk uses it on next: a range closed early is wrong as soon as the attached subtree has data there. It also needs no inherited rows and no separate term. The vertex reads the state it inherits where it has none of its own, so that the counts of the product and the composition of the vertex agree.

**A placement reads every node through deletions.** Where a deletion leaves a node gapped, its state there is the state the deletion removed. The passes index the rows beyond a deletion by these states, as ranged tables with a count per state, so the vertex counts a deleted range by them (`fn collecting_obs()`) and the range enters the product as a ranged group. One walk up the tree reads the states of a set of ranges (`Reading::Ancestral` in [path_states.rs](../../packages/treetime/src/partition/marginal/sparse/path_states.rs)). Only sequence that no ancestor has, gained by an insertion below, stays gapped and explicit, as in the passes. The candidate sites take the states of the vertex from the same reading, not from the labels of rows, which at a node gapped in the passes are only the most likely state. An insertion whose upper end has an ancestral state is a substitution and is listed as explicit sites. Reading a deleted range with gaps instead loses the evidence beyond it wherever the parent is gapped too: 3 log 4 on the first case the dense comparison found. Sites of a range are never handled one by one.

### The walk

Write `out[v -> w]` for the message at `v` of everything except the side of `w`. Pruning the subtree below the edge `p -> s` starts the walk at `p`, where `out[p -> w]` is the product of the remaining arms of `p`, the pruned child and `w` left out. Crossing an edge gives the recurrence: at `v`, arriving from `u`, the factors of `out[v -> w]` are `out[u -> v]` propagated to `v`, a remote factor keyed by the changes of that edge, and the fitted messages of the other neighbours of `v`. The message of the subtree below the far end of a scored edge is the fitted message of that side, which the pruning does not change, so no pass is rerun.

`struct Walk` scores every edge within a radius at its middle, with the pendant length the subtree had. Each node it visits builds its collecting observation once (`Frame::new()`) and propagates every arm once; from `DIVISION_FROM` arms on, it takes their product in log space once and divides each target out of it, as `msg_to_child` does at polytomies.

**The parsimony filter** (`fn Walk::scores_within_slack()`) first covers the whole radius reading the keys alone: attaching on an edge costs one substitution per position that the keys of both ends list, outside the ranges where the subtree has no data. It keeps, for every place, the index of the place it was reached through, then marks the paths to the places within the slack of the cheapest and scores only those. Read through deletions, a subtree that carries the deleted states costs nothing on the edges of the deleted clade, where a gap read as a state cost one per site; this changes which places survive on gappy data.

**The stay.** Stays are read on the unrooted tree, where a binary root joins its two edges into one: below it, the subtree hangs from the other child, and a side leading up through it continues into the other child. Where the node the subtree hangs from keeps at most two other sides, those sides form one edge of the tree without the subtree, and attaching anywhere on it gives back the tree up to lengths. The dense test finds stays independently, as the places whose rebuilt tree has the leaf bipartitions of the tree. The walk crosses these edges but does not score them. `fn Walk::stay()` scores the tree as it is, as the product at the parent of all its sides, and every move is weighed against it; fitting the lengths of the stay will cover the places on the joined edge. A move elsewhere leaves the parent with two sides, which under a reversible model with the stationary prior at the root is the joined edge, and a root with one child is dropped, so the scores of moves need nothing else.

`test_placement_dense.rs` checks the walk against dense inference, which shares no likelihood code with sparse: random trees of 4 to 10 leaves and 24 sites, with nested deletions and insertions, `N` runs over whole clades and ambiguity codes, every subtree pruned. The walk must reach every edge outside the subtree, and every place must give the dense log-likelihood of the rebuilt tree and its gain over the tree within 1e-9.

### Still to build

- **Lengths.** Every place is scored at the middle of the edge with the original pendant. The old walk fitted the three arms by coordinate ascent, which was worth a few log units of the gain.
- **The slack of the filter**, calibrated on real data. Parsimony is not monotonic along the tree: on mpox the winner of one cut appeared at radius six after two shells that gained nothing, which is why the filter covers the whole radius first. The old `drop` rule, which stops where the likelihood falls, must not decide where the walk goes. Under gaps as missing data the earlier calibration kept every measured gain at slack zero; the reading through deletions is new and needs the same check.
- **Keys of insertions** list one position each; deletions no longer enter keys. Counting a deleted range still reads the stored sequence of the deletion state by state, linear in its length per count; counts per indel sequence would make it constant if measurements call for it.
- Choosing moves that do not overlap, applying them to the partitions in place, and the rounds of the `optimize` loop, all of which the removed implementation had ([kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md)).

## Gaps

The removed `optimize --regraft-radius N` ran the walk on a given or built tree. See [kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md) for the two phases, event collection, gain checks and parsimony filter. The maintainer recommends `--no-indels` for regraft rounds: the search scores sequence likelihood alone, and the optional indel term enters only in the final fit. For the pruning restriction below a binary root and other open defects, see "Known gaps" there.

- **Builder integration**: whether to call the loop directly from `treetime build` and the shared `--build-tree` path, with the partition from the samples
- **Coarse lengths during topology changes**: the maintainer selected coarser branch lengths until the topology stabilizes, but the loop does not use separate solver and convergence tolerances for this phase. Branch lengths took 1 to 2 s of a 20 s round on mpox. The walk took most of the time
- **Candidate filter**: at slack 1 mpox kept all of the full walk's gain at 79 % of the time and sc2 kept 98 % at 68 %. On rsv every tested slack lost 15 to 20 % of the gain
- **Moves without full passes**: revisit only if the passes dominate

Acceptance and measurements, against the parsimony tree, under one fixed model, scored after full branch-length optimisation by `treetime optimize` and by IQ-TREE with the topology fixed: `mpox/clade-ii/2000` and `sc2/5100` (the target, low diversity), `ebola/362` and `rsv/a/1000` (the prototype's cases). Measure time and peak memory per round.

> [!IMPORTANT]
> **Investigation required.** Compare peak memory of the combined build and refinement with that of the build alone.

### Later

Rate partitions by the number of Fitch changes per site, once a partitioning step splits the samples between reading and building; the walk and the loop already sum over partitions.
