# Sparse regraft walk: prototype measurements

This report measures the prototype of the likelihood SPR search on sparse messages, `fn regraft_scores()` in `packages/treetime/src/partition/marginal/sparse/walk.rs`. The algorithm is described in [kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md); the issues it leaves are listed there and under [Open questions](#open-questions).

## Accuracy against full recomputation

Each regrafted tree was written as Newick, read back and passed through the sparse marginal passes. The trees are the `T.nwk` trees of the earlier move experiments, with the non-uniform test GTR model.

| Dataset | Subtrees walked | Insertions | Checked by recomputation | Worst difference | Time per insertion |
|---|---|---|---|---|---|
| rsv/a/1000 | 100 | 4086 | 21 (radius 1 to 6) | 1.4e-6 | 0.72 ms |
| dengue/500 | 100 | 4005 | 21 (radius 2 to 6) | 5.1e-5 | 0.76 ms |
| lassa/L/200 | 100 | 4569 | 20 (radius 3 to 6) | 6.2e-4 | 3.6 ms |

The unit test `test_walk_scores_equal_the_regrafted_tree_likelihood` does the same for all 82 moves of the seven-leaf test tree in seven data cases (gaps, N runs, subtrees without data, ambiguity codes); the worst difference there is 2.2e-5.

## Finding a known move back

This check predates the optimisation of the best places and is superseded by [Rounds and external validation](#rounds-and-external-validation); it shows that the walk reaches the home place and that `drop = 10` rarely stops it before.

From `T`, 20 subtrees per dataset were moved to an edge 2 to 5 edges away, giving `T0`. On `T0` the marginal passes were rerun and the moved subtree walked to radius 8. "Restored" means the best-scoring place gives back the topology of `T` (equal rooted clusters).

| Dataset | `drop` | Insertions | Walk time (20 subtrees) | Restored | Best elsewhere | Home not reached |
|---|---|---|---|---|---|---|
| rsv/a/1000 | none | 996 | 712 ms | 16 | 4 | 0 |
| rsv/a/1000 | 50 | 332 | 225 ms | 16 | 4 | 0 |
| rsv/a/1000 | 10 | 258 | 194 ms | 16 | 4 | 0 |
| rsv/a/1000 | 3 | 224 | 159 ms | 14 | 6 | 2 |
| dengue/500 | none | 836 | 466 ms | 17 | 3 | 0 |
| dengue/500 | 10 | 224 | 103 ms | 16 | 4 | 1 |
| lassa/L/200 | none | 650 | 2043 ms | 16 | 4 | 0 |
| lassa/L/200 | 10 | 228 | 761 ms | 16 | 4 | 0 |

Where the best place is not home, the walk reached home and scored another place higher. `T0` keeps the branch lengths of the move (the joined edge has the summed length, the target edge is halved), and the branch lengths are not optimised, so with these lengths that other place is better. The comparison needs pendant and neighbour branch-length optimisation before it says anything about the search.

## Branch lengths of the best places

`fn optimize_insertion()` maximises an insertion over its three lengths by coordinate ascent ([kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md#insertion-site-table)). Two rounds converge (a third changes no score on rsv, dengue and lassa; one round loses 0.05 to 0.16 log units per subtree).

With the best three places optimised (`drop = 10`), the cases above where another place beat home change: the best place and home now differ by 0.3 to 1.8 log units instead of up to 145, and in all but one case the tree found scores above `T` with `T`'s own branch lengths. Those scores compare an optimised place with unoptimised lengths elsewhere in `T`, under the test model, so they overstate what the topology gains (see [Rounds and external validation](#rounds-and-external-validation)); restoring `T` is not the right criterion either; the remaining failure is one dengue case where `drop = 10` stopped the walk before it reached home.

## Rounds and external validation

A round walks every eligible subtree (radius 6, `drop = 10`, best three places optimised), applies the best non-overlapping moves and reruns the marginal passes. Eight to ten rounds were run on ebola/362 and rsv/a/1000 from `T` and from `T` with 30 random moves applied (2 to 5 edges each), with the test GTR model.

The walk's own scores compare its trees, whose lengths were optimised around every move, with `T` at its input lengths and under the test model. To isolate topology, `T`, the perturbed start and the end trees were each scored with their topology fixed and all branch lengths optimised, by `treetime optimize` (GTR inferred per tree; dense and sparse agree to 1e-5) and by IQ-TREE 3 (`-te`, GTR+F fitted on `T`; refitting per tree changes the differences by less than 0.2). Differences to `T` in each program:

| Tree | Walk's score | treetime GTR | IQ-TREE GTR | treetime GTR+Γ4 | IQ-TREE GTR+Γ4 |
|---|---|---|---|---|---|
| ebola, end from `T` | +28.8 | +6.9 | +8.6 | +5.6 | +7.2 |
| ebola, `T` + 30 moves | −1318.8 | −860.9 | −894.0 | −725.9 | −758.6 |
| ebola, end from `T` + 30 moves | +25.2 | +7.2 | +8.5 | +6.1 | +7.2 |
| rsv, end from `T` | +248.9 | −2.6 | −1.2 | −0.7 | −3.4 |
| rsv, `T` + 30 moves | −11346.1 | −7316.0 | −7331.8 | −6267.0 | −6265.7 |
| rsv, end from `T` + 30 moves | +269.5 | −7.1 | −5.9 | −4.7 | −7.7 |

- The two programs agree on the differences to within 1 to 3 log units, for small and large ones.
- The walk recovers all the loss of 30 random moves, and both starts end at trees of the same score.
- The topology the walk finds from `T` is about 7 log units better than `T` on ebola and 1 to 7 worse on rsv. The walk's own gains, +29 and +250, are mostly branch lengths and the test model, which has no transition bias and wrong base frequencies; on rsv, moves that look like gains under it are neutral or slightly negative under a fitted model.

Comparing absolute log-likelihoods across programs is meaningless here (they depend on the model); differences between trees within one program are the measure.

## Cost

At `drop = 10`, a subtree costs about 13 insertions. A round over all eligible subtrees (radius 6, best three places optimised) took 14 s on ebola/362 (714 subtrees) and 35 s on rsv/a/1000 (1928 subtrees) in the first version.

Three changes cut this without changing a single move of the rounds:

- **Partial groups** ([2026-12-13-sparse-partial-groups-missing-data.md](2026-12-13-sparse-partial-groups-missing-data.md)): the stored messages no longer list the sites where some children have no data. 14 → 12.8 s on ebola, 35 → 26 s on rsv.
- **Site table of an insertion.** The three messages of an insertion are gathered once into a table: a row per listed site and per state of each group of unlisted sites, with each message's profile and the number of sites. The score, the coordinate ascent over the three lengths and the final score are dense products of that table with the propagation matrices, where before every step combined messages again (13 combinations per optimised place). 12.8 → 5.6 s on ebola, 26 → 14 s on rsv.
- **Binary search in `range_contains`**, which scanned every range and is called per site in the walk and the passes. 5.6 → 4.6 s on ebola, 14 → 9.9 s on rsv.

Of the remaining time, building the tables (gathering the listed sites of three messages) and the walk's own combinations of the messages it carries are the largest parts.

Tried and dropped:

- **Skipping the optimisation of hopeless places.** The midpoint scores predict moves poorly: on rsv with 30 random moves, optimising only subtrees whose best other place scores within 10 log units of home at the midpoint lengths misses 44 of 451 moves and 1618 of 18989 log units of gain.
- **Filling the frame where it has no state**, with the state of a message that has data, so that those sites join the shared profiles instead of being listed. It is exact where the frame is unknown, wrong where it is a gap (the scores of the walk tests moved by up to 2.8 log units), and saved nothing measurable. Not listing the sites where no message has data broke the agreement between places: each such listed site adds log 4 to the combination, and the walk's scores rely on it being cancelled later.

## Open questions

Each is an issue:

- Cost: [kb/issues/N-build-regraft-walk-gathers-insertion-sites-anew.md](../issues/N-build-regraft-walk-gathers-insertion-sites-anew.md)
- Polytomies and the root: [kb/issues/N-build-regraft-walk-refuses-root-and-polytomy-parents.md](../issues/N-build-regraft-walk-refuses-root-and-polytomy-parents.md)
- Model and baseline: [kb/issues/M-build-regraft-walk-gains-unvalidated-under-a-fitted-model.md](../issues/M-build-regraft-walk-gains-unvalidated-under-a-fitted-model.md)
- Rounds without full passes: [kb/issues/N-build-regraft-rounds-rerun-the-marginal-passes.md](../issues/N-build-regraft-rounds-rerun-the-marginal-passes.md)
- A test of predicted against realised gains: [kb/issues/M-build-regraft-walk-predicted-gains-unchecked-against-realised.md](../issues/M-build-regraft-walk-predicted-gains-unchecked-against-realised.md)
- Partitions: the walk now sums over partitions ([kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md#partitions))

The rounds and the return experiments ran as ignored scratch tests that are not in the repository.
