# The schedule of the likelihood regraft search

## Motivation

[kb/reports/2026-12-19-large-scale-tree-building-benchmark.md](../reports/2026-12-19-large-scale-tree-building-benchmark.md) measured the native parsimony builder with likelihood regraft (`--regraft-radius 2 --regraft-slack 1`) against the standalone CMAPLE binary on up to 200,000 SARS-CoV-2 and 13,112 mpox genomes. CMAPLE built the better tree at every SARS-CoV-2 size and at mpox from 5,000 up, by 500 to 8,000 log units at the larger sizes, while our regraft arm was also the thing that limited scale: over the hour at 50,000 SARS-CoV-2 and at 10,000 mpox genomes.

A reading of both search implementations shows that the **move repertoire is not the difference**. Both do SPR only, and both re-attach exclusively by splitting a branch and creating a new internal node; neither offers attachment at an existing node as a separate candidate, and neither does TBR, a ratchet, random restarts or tree fusing. CMAPLE's NNI code is reachable only from `calculate_aRLT` under `--branch-support` and does not run in a default inference.

What differs is the **schedule**: which subtrees are proposed, how far the search reaches, and what stops it. This proposal collects the differences, the measurements that size them, and a design. It approves nothing.

## What the two searches do

TreeTime selects the subtrees due in each round through `fn propose_moves_where()` and `RegraftMemory::due()` ([packages/treetime/src/partition/marginal/sparse/regraft_round.rs](../../packages/treetime/src/partition/marginal/sparse/regraft_round.rs), [packages/treetime/src/optimize/topology/regraft.rs](../../packages/treetime/src/optimize/topology/regraft.rs)). For each selected subtree, it walks outward from the prune site, scoring candidate edges within `--regraft-radius` edges in all directions ([kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md); `fn descend()` and `fn ascend()` in [packages/treetime/src/partition/marginal/sparse/walk.rs](../../packages/treetime/src/partition/marginal/sparse/walk.rs)). Within the radius, the walk stops exploring past an edge scoring more than `drop` log units below the best place found so far in that walk. The default `drop` is 10.0 and `optimize` is 3 ([packages/treetime/src/optimize/params.rs](../../packages/treetime/src/optimize/params.rs)). `fn midpoint()` scores candidates at the target edge's midpoint with the pendant length unchanged; only the best `optimize` candidates get optimised arms.

CMAPLE's, per sweep, for every node marked outdated: walk outward from the prune site with **no topological bound at all**, stopping on `keepTraversing` (`tree/tree.cpp:4044`), which continues while

```cpp
(failure_count <= failure_limit_subtree ||
 lh_diff_at_node > (best_lh_diff - thresh_log_lh_subtree)) && able2traverse
```

with `failure_limit_subtree = 4` and `thresh_log_lh_subtree = 14 * log(L)` — 144 log units for SARS-CoV-2, 171 for mpox (`setupBlengthThresh`, `tree.cpp:301`; defaults `utils/tools.cpp:580-603`). Note the `||`: the default `strict_stop_seeking_placement_subtree = false` lets it continue when either test passes. Every candidate within `1.0 * log(L)` of the best approximate score gets all three arms optimised.

So the same rule we call `drop` exists in both, measured the same way — relative to the best place found so far in the walk, never relative to the root. Ours is 14 times tighter and, as measured below, never binds.

## What the measurements say

### The two settings of the benchmark were both binding, and lifting them beats CMAPLE

`ncov/5000`, seed 1, `--regraft-slack 1`, one run per cell. Trees scored as in the benchmark (`optimize --max-iter 1 --no-indels`, branch lengths and a GTR re-estimated with the topology fixed), parsimony over the variable sites:

| radius | `drop` | `--max-iter` | log-likelihood | parsimony | wall | rounds |
|---|---|---|---|---|---|---|
| 2 | 10 | 10 | −210,161.3 | 16,752 | 129 s | 10 (limit) |
| 4 | 10 | 10 | −210,077.9 | 16,746 | 142 s | 10 (limit) |
| 8 | 10 | 10 | −210,027.9 | 16,742 | 148 s | 10 (limit) |
| 16 | 10 | 10 | −210,023.2 | 16,742 | 171 s | 10 (limit) |
| 8 | 150 | 10 | −210,022.3 | 16,742 | 170 s | 10 (limit) |
| 2 | 10 | 30 | −210,125.9 | 16,750 | 293 s | 24 |
| 8 | 10 | 30 | **−209,973.6** | 16,741 | 312 s | 22 |
| 16 | 10 | 30 | **−209,961.0** | 16,741 | 377 s | 24 |
| CMAPLE | | | −209,987.9 | 16,752 | **15 s** | |

Three things follow.

**The beam is inert.** At radius 8, widening `drop` from 10 to 150 — past CMAPLE's 144 — gains 5.6 log units for 15% more time. The same holds on `ncov/500`, where radius 2 and radius 8 each give bit-identical likelihoods at `drop` 10 and 150. The walk runs out of edges long before it runs out of likelihood, so CMAPLE's much wider beam is not what separates the two searches.

**The radius was binding, and widening it is nearly free.** Radius 2 to 8 gains 133 log units for 15% more time, because the `slack 1` parsimony filter absorbs the wider neighbourhood: places scored rise only 12% (1.72 M to 1.93 M). It saturates by 8; radius 16 adds 4.7 more.

**The iteration cap was binding, and the loop does converge.** Every `--max-iter 30` arm stopped on its own at 22 to 24 rounds. The claim below that the phase does not converge is an artefact of the cap, not a property of the search.

Together, radius 8 with 30 iterations is **14 log units better than CMAPLE**, and radius 16 is 27 better; our parsimony score is lower than CMAPLE's at every arm from radius 4 up. The quality deficit of the benchmark was therefore a configuration artefact and not a limit of the search. What remains is cost: 312 s against CMAPLE's 15 s, a factor of 21, for a slightly better tree.

On `mpox/clade-ii/2000` the same settings bind and the loop likewise converges at 22 rounds, but the return is far smaller: radius 2 to 8 gains 38 log units for 74% more time, against 133 for 15% here, and radius again saturates by 8. We already beat CMAPLE at that size and setting. The two datasets therefore want different radii, and the mpox result at 5,000 and above — where CMAPLE did win — could not be rechecked inside the benchmark's one-hour limit.

This reorders the design below. Reachability is not the binding constraint at `ncov/5000` once the radius is 8, so the case for the climb-and-descend schedule (B) now rests on cost and on the ladder finding rather than on places the search cannot reach. The case for the parsimony generator (C) and for staleness tracking (D) is strengthened, because cost is what is left — and the mpox economics, where a wider radius costs five times more per log unit than on SARS-CoV-2, say that paying for reach with a bigger radius does not scale to longer genomes.

### At the benchmark's settings we stopped at the iteration cap

Every regraft run of the benchmark ended at `--max-iter 10` while still gaining:

| run | rounds | total gain | gain in the last round |
|---|---|---|---|
| ncov/5,000 | 10 (limit) | 624 | 12.8 |
| ncov/10,000 | 10 (limit) | 1,123 | 12.5 |
| ncov/20,000 | 10 (limit) | 1,936 | 19.5 |
| mpox/2,000 | 10 (limit) | 1,034 | 1.4 |
| mpox/5,000 | 10 (limit) | 3,169 | **197.1** |

The mpox/5,000 gains are not even monotone (1437, 88, 47, 19, 15, 774, 54, 131, 94, 197). CMAPLE runs 2 outer rounds of 1 sweep plus up to 20 sub-rounds each, stopping when a round gains less than `thresh_entire_tree_improvement` = 1.0 (`tree.cpp:1386`). As the sweep above shows, our loop also converges when allowed to: the cap, not the search, was ending these runs.

### The benchmark re-proposed every subtree each round

The benchmark used a full round: every edge was considered, with `prunable()` excluding subtrees under a binary root. The cost did not fall as the search converged. Current production rounds use the selective schedule described under design D; the full-round `fn propose_moves()` is test-only.

| run | accepted moves | places scored | places per accepted move |
|---|---|---|---|
| ncov/10,000 | 318 | 4.0 M | 12,594 |
| ncov/20,000 | 563 | 13.6 M | 24,207 |
| mpox/5,000 | 123 | 14.2 M | **115,050** |

At ncov/10,000, round 1 scored 421,495 places for 162 moves and round 10 scored 386,205 for 7. CMAPLE's sweep visits only `node.isOutdated() && node.getSPRCount() <= 5`, where `updatePartialLh` marks outdated exactly the nodes whose likelihoods changed, so its later sub-rounds are nearly free.

### Proposal scoring is the cost, not the message passes

[kb/issues/N-optimize-regraft-walk-dominates-a-round.md](../issues/N-optimize-regraft-walk-dominates-a-round.md) measured proposals at 743 of 768 ms and 252 of 261 ms of a round. The marginal passes are about 3%. Making the messages incremental optimises the 3%; the schedule optimises the 97%.

### Global parsimony search is affordable at this scale, and it converges

The builder's `place_exhaustive()` (`packages/treetime/src/build/placement.rs#L126`) is a root-down branch-and-bound over the whole tree with an admissible bound `c(v) - d(v)`, and the parsimony SPR calls it for every node, globally, every round. On `ncov/100,000` it ran **6 refinement rounds and stopped because round 6 moved nothing**: 114,065 subtrees per round, about 167 M candidate positions per round, roughly 1.0 G positions, inside the 27-minute total run.

Comparing throughputs on the same dataset family: about **615 k parsimony positions/s** against about **12 k likelihood places/s** for the regraft walk (13.6 M places in 1,141 s at ncov/20,000). Parsimony candidate evaluation is roughly 50 times cheaper per candidate, is global, and converges, where the local likelihood walk is bounded and does not.

### Edges are the wrong unit of distance

[kb/issues/M-build-rebuild-radius-in-branches-misses-ladder-errors.md](../issues/M-build-rebuild-radius-in-branches-misses-ladder-errors.md) measured that on `sc2/4500`, 41% of the misplaced tips of conflicting splits lie more than 10 branches from their split but only 11 substitutions away, along chains of single-substitution branches. SARS-CoV-2 and mpox trees have that shape, so a radius of 2 edges spans almost no divergence. CMAPLE counts the same way we should: its upward extension climbs branches of zero length for free and decrements its step budget only on informative ones (`tree.cpp:778-781`).

## Design

Four changes, each measurable on its own. They compose, and the first is a prerequisite for the second.

### A. Measure the neighbourhood in divergence, not in edges

Replace `max_radius` in edges with a budget in substitutions. This addresses the ladder finding directly and makes the regraft neighbourhood use the same metric that [kb/proposals/native-parsimony-tree-builder.md](native-parsimony-tree-builder.md) axis B4 recommends for the rebuild ball, so one definition serves both searches.

### B. Climb, then descend, with the budget on the enclosed subtree

Rather than spreading outward from the prune site, ascend from it and then search downward from the ancestor reached. CMAPLE already uses this shape for sample placement: `upward_search_extension` = 5 informative branches, then a second search from there (`tree.cpp:764-790`).

The two schedules reach **different sets of places**, which is the point. An outward walk reaches a target only through a corridor of intermediate attachment points each within the beam; a descent from an ancestor arrives at the same target from above, crossing no corridor. On a ladder that is the difference between reaching the tips of the finding above and not.

Bound the climb by the **number of candidate edges enclosed**, `K`, rather than by a count of steps: ascend until the subtree below the current ancestor holds at least `K` of them, then descend under the parsimony bound. The scope of a fixed step count swings with local tree shape in the direction that hurts — climbing 10 steps encloses some 10 to 20 tips on a ladder and some 1,000 in a balanced region — so a step count is at once too timid where the errors are and too costly where they are not. A budget in enclosed edges gives uniform O(n·K) cost, climbs deep where it is cheap, and subsumes both extremes: small `K` is a local search, `K` = |tree| is a global one.

### C. Generate with parsimony, judge with likelihood

The beam prunes **continuation**, but only after the node has been scored: the likelihood evaluation is paid to learn that it should have been skipped. An admissible parsimony bound skips whole subtrees without scoring them. Since scoring is 97% of a round, the distinction compounds.

So the descent of B is a parsimony branch-and-bound, as `place_exhaustive` already is, and likelihood scores only the survivors, with the beam applied among them where it compares like with like. The parsimony filter already exists over the optimize graph (`fn parsimony_targets()` in [packages/treetime/src/partition/marginal/sparse/walk/parsimony.rs](../../packages/treetime/src/partition/marginal/sparse/walk/parsimony.rs)); it is currently fenced inside `max_radius`.

Estimated cost per round at ncov/20,000, from the throughputs above:

| schedule | work per round | time per round |
|---|---|---|
| today: outward, radius 2, likelihood only | 1.36 M likelihood places | ~114 s (measured) |
| likelihood-only descent, pruned to ~1% of edges | ~8 M likelihood places | ~11 min |
| parsimony branch-and-bound + likelihood on ~10 survivors per subtree | 29 M parsimony + 0.2 M likelihood | ~65 s |

The gated version is global and cheaper than what runs today; the ungated likelihood descent is about six times more expensive and still not global. These are estimates from two measured rates, not a measurement of the design.

### D. Propose only where something changed — implemented, measured

> [!NOTE]
> **Done**, at `ccf98105f`. The round keeps the nodes each walk read and, after a round that moved something, walks only the subtrees whose walk read a node the moves changed, those whose move the overlap check dropped, and those never walked. On `ncov/5000` at radius 8 this builds the same tree in 216 s instead of 312 s; at `ncov/10000` it is 37% faster at a fixed round count. The saving in walks is much larger than the saving in time, because the walks it skips are the cheap ones — see [kb/reports/2026-12-19-regraft-staleness.md](../reports/2026-12-19-regraft-staleness.md), which redirects the next step to caching a node's child products rather than to a better staleness rule.

`RegraftMemory` records each walk's domain, the moves rejected by the overlap check, and the nodes touched by applied moves or topology cleanup. With touched nodes recorded, the next round walks unseen subtrees, subtrees with a rejected move, and subtrees whose recorded domain meets those nodes. With no touched-node set, it walks every subtree. Branch-length updates alone do not mark domains. This is a heuristic: distant scores can change when branch lengths are refitted. See [kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md#which-subtrees-a-round-walks) for the rule and its limits.

### Also worth fixing, cheaply

`fn midpoint()` sets `to_subtree` to the subtree's old pendant length at its old home ([packages/treetime/src/partition/marginal/sparse/walk.rs](../../packages/treetime/src/partition/marginal/sparse/walk.rs)). This can affect which candidates enter the shortlist before arm optimisation; the size of that effect needs measurement. One proposed estimate uses the parsimony pre-walk: `fn cross()` in [packages/treetime/src/partition/marginal/sparse/walk/parsimony.rs](../../packages/treetime/src/partition/marginal/sparse/walk/parsimony.rs) updates differences across an edge. The proposal places the split at `k/m` from the parent, with `k` removed differences over `m` substitutions, and uses the residual difference count for the pendant. This estimate needs validation, including `m = 0`, ambiguity, missing data and multiple partitions. The filter would have to become unconditional, or the counts would need to be computed in the likelihood walk.

## Open questions

- Whether a divergence budget should be calibrated per dataset (as CMAPLE scales its thresholds by `log(L)`) or fixed.
- Whether `K` is better defined over candidate edges or over enclosed tips, and its default.
- Whether the regraft phase should stop on a gain criterion rather than `--max-iter`, and what the criterion is, given that any applied move clears the likelihood history (`loop_history.rs#L55`).
- Whether the parsimony generator inherits the builder's known limits at this scale: the placement bound counts all substitutions below a node rather than query-relevant ones ([kb/issues/N-build-placement-bound-ignores-which-sites-differ.md](../issues/N-build-placement-bound-ignores-which-sites-differ.md)), and the parsimony search is stuck above the reference on divergent data ([kb/issues/M-build-search-stuck-above-reference-on-divergent-data.md](../issues/M-build-search-stuck-above-reference-on-divergent-data.md)). Neither matters for SARS-CoV-2 or mpox; both would for RSV-like diversity.
- Whether moving a subtree with only the plurality state set of its children ([kb/issues/N-build-moves-miss-root-states-absent-from-children.md](../issues/N-build-moves-miss-root-states-absent-from-children.md)) costs the parsimony generator candidates the likelihood tier would have taken.

## Not the difference

Recorded so that they are not re-investigated:

- **Rerooting.** CMAPLE seeks a better root up to three times after placement (`tree.cpp:987-1067`) because its root frequencies and mutation matrix are estimated separately and need not be mutually stationary, so its effective model is not reversible. Ours is reversible by construction ([kb/algo/gtr.md](../algo/gtr.md)), with root-invariance tests (`test_marginal_sparse_log_lh_root_invariance_reversible_model`), so root placement cannot change our likelihood. The root matters to us only in that `prunable()` refuses subtrees under a binary root ([kb/issues/M-optimize-regraft-walk-refuses-subtrees-below-a-binary-root.md](../issues/M-optimize-regraft-walk-refuses-subtrees-below-a-binary-root.md)).
- **The move repertoire**, as above.
- **Incremental messages**, which are the 3%. The storage would support them — messages are `EdgeMap`s keyed by edge, so entries can be replaced without reindexing — but `GraphSchedule::new` and `PathStates::new` are rebuilt per pass (`.../sparse/backward.rs#L40-43`), and our sparse distributions are relative to Fitch references, so a local change can alter which sites a subtree represents and not only their values. CMAPLE meets the same problem and answers it with `integrateMutations` plus a cheap `areDiffFrom` test that stops propagation once a recomputed vector matches the cache. Worth doing after the schedule, not before.

## Issues

- [kb/issues/N-optimize-regraft-distance-budget-undecided.md](../issues/N-optimize-regraft-distance-budget-undecided.md): divergence budget (A)
- [kb/issues/N-optimize-regraft-climb-and-descend-schedule-unmeasured.md](../issues/N-optimize-regraft-climb-and-descend-schedule-unmeasured.md): traversal schedule and enclosed-edge budget (B)
- [kb/issues/N-optimize-regraft-global-parsimony-generator-unmeasured.md](../issues/N-optimize-regraft-global-parsimony-generator-unmeasured.md): parsimony candidate generation beyond the local radius (C)
- [kb/issues/N-optimize-regraft-attachment-arm-estimates-unmeasured.md](../issues/N-optimize-regraft-attachment-arm-estimates-unmeasured.md): attachment-arm estimates before shortlisting
- [kb/issues/N-optimize-regraft-walk-recomputes-child-products-per-walk.md](../issues/N-optimize-regraft-walk-recomputes-child-products-per-walk.md): remaining work after selective rounds (D)
- [kb/issues/M-optimize-regraft-radius-and-iteration-cap-leave-likelihood-on-the-table.md](../issues/M-optimize-regraft-radius-and-iteration-cap-leave-likelihood-on-the-table.md): existing radius and iteration-cap choices
