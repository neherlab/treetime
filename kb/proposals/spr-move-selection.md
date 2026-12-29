# Picking SPR moves for a round

> [!NOTE]
> Proposal, 2026-12-29, revised after review the same day. It follows [likelihood-spr-refinement.md](likelihood-spr-refinement.md), where scoring a placement (`struct Placements`) and applying moves (`struct MoveBatch`) are built and tested.
>
> **Status:** sections 1 to 5 are built, test-only, in `rounds.rs`: candidates, footprints, the selector with its rejection counts, acceptance by halving, and rounds that work on copies, so a rejected round leaves the tree untouched. Measured in [2026-12-29-spr-rounds.md](../reports/2026-12-29-spr-rounds.md):
>
> - Rounds pass IQ-TREE's likelihood on ebola and rsv.
> - Compatible moves interact by at most 5e-6 log units.
> - `min_gain` should be about 1e-3, not 0.1.
> - The search costs about 100 times the pass and is the next thing to work on.

## The problem

SPR rounds run inside the branch-length loop of `optimize`. A round searches every prunable subtree on the messages of one pass, and must decide which of the proposed moves to apply together before one pass rebuilds the messages. The aim is to maximise the realised gain per round while keeping a round that finds nothing cheap.

A move applied alone gives exactly its predicted log-likelihood (`test_applied_moves_give_their_predicted_log_lh`, within 1e-9 under exact folding). Moves applied together do not, because each was scored against the tree before the round. Three kinds of interference:

| Kind | Example | Treatment |
|---|---|---|
| Structural conflict | One move destroys the other's target edge, or moves the subtree it lies in | Always reject |
| Overlapping state updates | Two moves rewrite the same local observations or branch lengths | Reject at first; measure what it costs |
| Statistical interaction | Moves that are structurally independent change each other's likelihood through the messages | Measure and control |

The removed implementation saw statistical interaction on Zika86: 8 non-overlapping moves predicted 1,425.0 log units together and realised 1,430.1 ([sparse-regraft-walk.md](../algo/sparse-regraft-walk.md), "Accuracy"). How it depends on the distance between moves has not been measured.

The reference gain is modest: our parsimony tree is 9.2 log units behind IQ-TREE's search on ebola and 19.6 on rsv, both with branch lengths fitted under JC69 ([2026-12-29-spr-headroom.md](../reports/2026-12-29-spr-headroom.md)). IQ-TREE's result is a reference, not a proven upper bound.

## Proposal

### 1. One baseline: the current tree

A round starts from branch lengths that are already roughly optimised. The messages it searches must belong to the current topology and lengths, which holds when the round follows the pass that ends a branch-length iteration. Then one definition of gain serves every purpose:

Δℓ_m = ℓ(fitted move m) − ℓ(current tree)

The likelihood of the current tree comes from the preceding pass, and all subtree searches share it. Δℓ_m decides:

- whether a candidate passes `min_gain` (0.1 before);
- its priority in the greedy selection;
- its share of the predicted gain of a batch;
- the reference gain of the fallback.

The standard search no longer fits the stay. `Placements::fitted_stay()` stays as a diagnostic and a test facility. During benchmarking it measures how often fitting the stay would have changed an acceptance, which tells whether roughly optimised lengths are enough.

### 2. Candidates

For every prunable edge, `Placements::fitted(radius, slack, shortlist)` returns up to `shortlist` places with fitted lengths, best first. Every place with Δℓ above `min_gain` is a candidate. A subtree keeps all its shortlisted places: if its best place is blocked, a lower-ranked one can still be taken. The selection takes at most one place per subtree.

### 3. Footprints and compatibility

A move's **footprint** is the set of nodes whose neighbourhood it changes, in the tree before the round. For the subtree below `p -> s` attached on the target `u -> v`, the footprint is:

- the nodes of the path from `p` to `u`;
- `s` and `v`;
- the grandparent and the sibling for `Site::Binary`, the sibling for `Site::Root`.

Below a polytomy, `p` stays and its other children keep their edges, so they are not in the footprint. That makes margin 0 narrower than the removed `fn non_overlapping()`, which took every neighbour of the pruned parent, including the other children of a polytomy. A `margin` widens the footprint by every node within `margin` edges. Widening both footprints by `m` excludes pairs up to `2m` edges apart.

Two moves are **compatible** when their footprints are disjoint and neither footprint lies inside the other's subtree. A move inside a subtree that moves can't be predicted, and a target inside another move's subtree puts that subtree's root on the path.

The removed implementation's argument carries over and makes the check cheap. A footprint is connected and contains its subtree root. So a footprint disjoint from a chosen one can reach into the chosen subtree only if its own root lies inside it. The selector keeps the occupied nodes and the chosen subtree roots, with their ancestors marked. A candidate costs the size of its footprint plus one walk up its own ancestors.

The selector counts the candidates it rejects, and their summed Δℓ, by cause:

- a shared pruning or attachment endpoint;
- a shared interior path node;
- nested subtrees;
- the margin only.

These counts show what the conservative footprint gives up. The incremental `MoveBatch` may later allow more combinations, and the counts show whether it's worth relaxing.

### 4. Greedy selection

Sort candidates by Δℓ, with ties broken by edge keys so that rounds are deterministic. Take each candidate that is compatible with every move already taken and whose subtree hasn't moved yet. Every move taken must apply: the batch asserts `MoveBatch::applies()` and turns a refusal into an internal error, since compatible footprints make a refusal a bug.

### 5. Applying a batch: acceptance, fallback, rollback

Let Δℓ_best be the gain of the best single candidate.

1. Select compatible moves in decreasing order of Δℓ.
2. Save the state: the partitions' observations and node states without their messages, the graph and the lengths.
3. Apply the batch in one `MoveBatch`, `finish()`, then one pass.
4. Accept if the realised gain reaches Δℓ_best − ε.
5. Otherwise restore the saved state and retry with the better half of the batch by Δℓ.
6. Repeat until a batch is accepted or one move remains.
7. If that single move does not realise Δℓ_best − ε either, restore the original state and end the refinement.

**Guarantee:** a round never leaves the tree worse than it found it. Every round that changes the tree gains at least Δℓ_best − ε.

**Tolerance ε.** Under exact folding a single move realises its prediction within 1e-9. Under the default folding (relative 1e-3, absolute 1e-9) the passes and the placement scores both carry folding error, so ε must cover it. Set it from the measured spread of predicted against realised single moves under the default folding, and check it is well below `min_gain`.

**Rollback memory.** Measure what the saved state costs on Lassa and mpox. If it is large, look at a sparse undo that keeps only the edges and nodes the batch touched.

**Acceptance rule.** Also measure whether requiring the batch to reach Δℓ_best is useful in practice, compared with requiring only a positive realised gain.

Log the predicted and realised gain of every batch, and every fallback step.

### 6. The schedule inside `optimize`

```
initial tree
  → optimise branch lengths
  → pass: likelihood and messages
  → search and select SPR moves ── none passes min_gain ──→ final optimisation
  → apply the batch, pass, check the gain ── short of Δℓ_best − ε ──→ fallback
  → optimise branch lengths
  → next round
```

As before, zero-length edges are not collapsed until the topology refinement ends: collapsing them made the removed implementation alternate between two trees. How far the branch lengths must converge between rounds is the open question. Compare:

- full branch-length convergence between rounds;
- one or a few branch-length iterations between rounds;
- several SPR rounds with no branch-length fit in between.

The fitted-stay diagnostic measures what each schedule leaves on the table.

## Measurements before deciding the rest

1. **Interaction against distance.** On the branch-length-optimised parsimony trees of ebola and rsv, take the top candidates of the first round. For pairs of compatible moves, record I_ij = ℓ_ij − ℓ_0 − Δℓ_i − Δℓ_j, with:
   - the shortest topological distance between their footprints;
   - the shortest summed branch length between them;
   - the number of substitutions between them;
   - the two single gains;
   - the absolute and relative interaction.

   Topological distance alone misleads on low-diversity trees with many zero-length edges, so the other two distances matter. The negative tail of I decides how often the fallback runs, and so the margin. Each pair costs one batch and one pass, so a few hundred pairs on ebola take minutes.
2. **Rounds against the reference.** The start and end trees both get branch lengths optimised, under the same model and objective as the headroom report (JC69, no indels). Per round, report:
   - the moves selected, and the counts rejected by cause;
   - predicted against realised gain, and the fallback steps;
   - the gain from SPR batches separately from the gain of the branch-length fit that follows;
   - CPU split between proposals and passes.

   Report the total gain against the 9.2 and 19.6 log units. Slack zero is the primary setting, since resolving parsimony ties matters; then measure what larger slacks add. If the gain is a small part of the reference, or proposals dominate a round, stop before wiring anything into `optimize`.
3. **Shortlist depth:** gains with one candidate per subtree against up to three.
4. **Branch-length convergence:** fitted-stay gains on a fully optimised tree, and after incomplete branch-length iterations, under the schedules of section 6.

## Later, only if measurements call for it

- **Relaxed footprints**, if the rejection counts show large gains lost to overlapping state updates that the incremental batch could handle.
- **Re-searching only what changed.** Parsimony costs depend only on keys and Fitch states, which change only near the last round's footprints. A later round could re-search only subtrees whose radius meets a changed node. Worth it only if proposals dominate.
- **Keeping the path a candidate was reached by**, to save the footprint walk and `path_between()` in `MoveBatch::apply()`.
- **Repairing messages incrementally** in place of one full pass per batch, only if profiling shows the pass dominates.

## Tests

- **Compatibility** on hand-built trees: shared path nodes, a candidate inside a chosen subtree, a chosen move inside a candidate's subtree, a target inside a chosen subtree, the root and polytomy cases, margins 0 and 1, and the rejection counts by cause.
- **Alternative placement:** a subtree's best place is blocked and a lower-ranked compatible place of the same subtree is taken.
- **Every selected move applies.** On the random trees of `test_placement_dense.rs`, the moves of each round apply in sequence and the batch matches the rebuild from the leaves (`Partitioned::moved()`).
- **Order independence:** compatible moves applied in different orders give the same topology, likelihood and sparse observations.
- **Forced fallback:** a batch of individually improving moves whose interaction loses, built by hand, halves to the best move.
- **Rollback:** a restored tree reproduces the original likelihood, observations and the candidates of a new search.
- **Empty rounds:** when every proposal is rejected, nothing that persists changes.
- **Default folding:** acceptance and fallback under the production folding, with ε.
- **No round loses:** on random trees, every round that changes the tree gains at least Δℓ_best − ε.
- **The selector replaces the greedy loops of the tests.** `best_moves()` and the `moved(&moves).is_none()` loop in `test_moves_on_partitions_of_one_alignment_keep_its_indels` use the selector, so the partition tests run the batches a real round would.

## Where it lives

A new test-only `rounds.rs` next to `regraft.rs`, until the rounds earn their place in `optimize`. It holds the candidate type, footprints, the selector with its rejection counts, and the round driver with fallback and rollback.
