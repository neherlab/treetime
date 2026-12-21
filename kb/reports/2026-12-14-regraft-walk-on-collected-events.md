# Regraft walk on collected events: rounds and cost

This report records steps 1 and 2 of [kb/proposals/likelihood-spr-refinement.md](../proposals/likelihood-spr-refinement.md): the test of predicted against realised gains, and the walk rewritten on keys collected from edge events instead of node sequences, with pruning below polytomies. The algorithm is described in [kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md).

## Predicted against realised gains

`test_regraft_round_realises_the_predicted_gains_of_its_moves` (`packages/treetime/src/partition/marginal/sparse/__tests__/test_regraft_round.rs`) applies 15 random moves to the Zika86 tree (seed 20,261,214), runs the passes under the non-uniform test GTR model, walks every prunable subtree (radius 6, `drop` 10, 3 places optimised), chooses non-overlapping moves with a predicted gain above 1e-3 and applies them, then reruns the passes.

| Walk | Moves chosen | Predicted gain | Realised gain |
|---|---|---|---|
| Sequences, binary parents only | 6 | 1,198.3 | 1,195.5 |
| Collected events, polytomies pruned | 8 | 1,425.0 | 1,430.1 |

The prototype's bias (86 predicted against 18 realised) does not recur. The test asserts agreement within 0.5 % of the prediction plus the fold accuracy per move.

## Cost of a round on sc2/2844

One round over all 4,454 subtrees of the sc2/2844 test tree, radius 2, `drop` 10, 3 places optimised, release build, one thread. The marginal passes take 1.5 s.

| Version | Round | Combinations | Listed sites per combination |
|---|---|---|---|
| Collected events | 174 s | 55,313 | 1,680 |
| Key entries skipped where their message has no data | 56 s | 55,313 | 286 |
| `PathStates` built once per round | 49.6 s | 55,313 | 286 |
| Subtrees walked in parallel, 12 threads | 8.0 s | 55,313 | 286 |

All versions choose the same 226 of 1,653 proposed moves, with a predicted gain of 241.2. Radius 4 proposes 1,705 moves, chooses 222 and predicts 301.1, at 239 s before the second change.

Before the second change, the round split into 133 s for combinations (61 s gathering listed sites, 3 s group specs, the rest `combine_messages`), 19 s scoring insertions, 16 s optimising the best places, 11 s reading frame states from `PathStates`, 5 s building `PathStates` once per subtree, and 3 s collecting keys. Per combination, the messages carried 325 key entries and 70 listed sites each, about 9 messages, and the frame 192 sites without a character.

The listed sites came mostly from child keys. A child's key lists the child's unknown ranges, where the child's message has no data and its reference is unknown either way, so these entries only made the sites explicit. Skipping them leaves the moves and the scores unchanged and the tests pass.

## Remaining cost

A combination now costs about 0.5 ms, close to a combination of the passes (1,951 internal nodes, two passes, 1.5 s), but a round does 28 times as many combinations as the passes. On 12 threads a round costs about five times a run of the passes. The candidate filter of step 5 reduces the subtrees walked and the places scored. The frame's own sites without a character are still listed one by one ([kb/issues/N-build-regraft-walk-gathers-insertion-sites-anew.md](../issues/N-build-regraft-walk-gathers-insertion-sites-anew.md)).
