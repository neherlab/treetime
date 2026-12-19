# Proposing only near the last moves: what staleness tracking buys

[kb/proposals/regraft-search-schedule.md](../proposals/regraft-search-schedule.md) axis D asks the regraft round to propose only where something changed, after measuring that a round costs 12,594 scored places per accepted move at `ncov/10000` and 115,050 at `mpox/5000`, because `propose_moves` walked every edge of the graph every round. This report measures the implementation.

## What was implemented

Each walk now returns its **domain**, the nodes it read; a round remembers the last domain of every subtree and, after a round that moved something, walks only the subtrees whose domain holds a node the moves changed, those whose proposed move the overlap check dropped, and those never walked. Nodes that the iteration's polytomy cleanup relinked count as changed. [kb/algo/sparse-regraft-walk.md#which-subtrees-a-round-walks](../algo/sparse-regraft-walk.md#which-subtrees-a-round-walks) describes the rule; a round that finds nothing this way is followed at once by a round over every subtree, so the phase still ends only when a full round moves nothing.

This is a **heuristic, not an identity**. Each iteration re-optimises every branch length, not only the ones near the moves, so a skipped subtree's places do shift, and a move can go unseen for a round. It is not lost: the full round that ends the phase sees it.

## Setup

Machine, data, builder and scoring as in [kb/reports/2026-12-19-large-scale-tree-building-benchmark.md](2026-12-19-large-scale-tree-building-benchmark.md): 8 cores, 8 threads, one job at a time, otherwise idle; `optimize --build-tree --tree-builder native-parsimony --no-indels --regraft-slack 1 --seed 1`. `before` is `ee53684c7`, `after` is `ccf98105f` with the memory. Both arms of a pair ran on this machine under this protocol; the `ncov/5000` and `mpox/2000` `before` numbers are the sweep runs of [kb/issues/M-optimize-regraft-radius-and-iteration-cap-leave-likelihood-on-the-table.md](../issues/M-optimize-regraft-radius-and-iteration-cap-leave-likelihood-on-the-table.md). Run directories are `.out/bench-large/speed/`; the script is `dev/bench/speed_arm.sh`.

`score` is the sequence log-likelihood of `optimize --max-iter 1 --no-indels` on the finished tree. Where the run crashed (below) there is no tree, and the column reports the last in-run likelihood instead, marked †.

## The converged cases: same tree, less time

Both datasets converge inside the cap at radius 8 with 30 iterations, so the two schedules can be compared on equal terms.

| Dataset | Schedule | Wall | Rounds | Subtrees walked | Places scored | Score | Parsimony |
|---|---|---|---|---|---|---|---|
| `ncov/5000` | full | 312 s | 26 | 188,942 ‡ | 4.11 M | −209,973.6 | 16,741 |
| `ncov/5000` | memory | **216 s** | 26 | 60,874 | 2.82 M | −209,973.6 | 16,741 |
| `mpox/2000` | full | 1,513 s | 26 | 70,772 ‡ | 10.03 M | −338,103.2 | 7,056 |
| `mpox/2000` | memory | **1,364 s** | 26 | 36,920 | 8.94 M | −338,102.3 | 7,056 |

‡ The full schedule does not log the count; it walks every prunable subtree every round, so this is the round count times the subtrees of the tree.

On `ncov/5000` the two schedules take the same moves in the same order and end on the same tree, for **31% less time**. On `mpox/2000` the tree is equivalent (0.9 log units apart, same parsimony) for **10% less time**.

## The saving is much smaller than the saving in walks

That 10% is the finding worth keeping. On `mpox/2000` the memory cuts the subtrees walked by 48% but the places scored by only 11%:

| | Subtrees walked | Places scored | Places per walk |
|---|---|---|---|
| first round (every subtree) | 2,722 | 386,167 | 142 |
| a later round (memory) | ~1,130 | ~366,000 | **324** |

The walks the memory skips are the cheap ones. What survives is the walks with large neighbourhoods, and those are concentrated at the polytomy hubs of these trees: a hub's own children are in the footprint of any move at that hub, and a pruned subtree hanging off a hub reaches all of the hub's children inside the radius. So the rule keeps exactly the expensive walks due.

This says where the next lever is, and it is not a better staleness rule. In the walk, `behind_each` recomputes the leave-one-out products over a node's children for every walk that passes through it, and those products depend only on the node, its children's stored messages and the keys of its child edges — never on which subtree is being pruned. At a hub with hundreds of children, visited by hundreds of walks per round, they are recomputed hundreds of times. Caching them per round is the obvious next step, and it is exact rather than heuristic. Filed as [kb/issues/N-optimize-regraft-walk-recomputes-child-products-per-walk.md](../issues/N-optimize-regraft-walk-recomputes-child-products-per-walk.md).

## The cap-bound cases: faster, and the heuristic costs something

Above 5,000 sequences the runs stop at the iteration cap rather than converging, and both arms then crash in the final phase on [kb/issues/H-optimize-regraft-sparse-edge-profile-pairing-underflows.md](../issues/H-optimize-regraft-sparse-edge-profile-pairing-underflows.md) — the known fault, which both binaries hit at the same point, so it is not a consequence of this change. There is no tree to score; the likelihood column is the last in-run value and the trees are not fully comparable.

| Dataset | Schedule | Wall | Rounds | Places | Likelihood at the cap † |
|---|---|---|---|---|---|
| `ncov/10000`, r8 | full, 30 iter | 1,066 s | 30 (cap) | 12.98 M | −359,289.5 |
| `ncov/10000`, r8 | memory, 30 iter | **673 s** | 30 (cap) | 8.56 M | −359,340.2 |
| `ncov/10000`, r8 | memory, 45 iter | 793 s | 45 (cap) | 10.35 M | −359,306.1 |
| `ncov/20000`, r2 | full, 10 iter | 1,011 s | 10 (cap) | 13.63 M | −574,384.4 |
| `ncov/20000`, r2 | memory, 10 iter | **819 s** | 10 (cap) | 10.95 M | −574,391.6 |

Reading these honestly:

- The time saving holds at scale: **37%** at `ncov/10000`, **19%** at `ncov/20000`.
- At a **fixed round count** the memory run is behind, by 51 log units at `ncov/10000` and 7 at `ncov/20000`, because it has explored less per round and neither run has converged.
- At **fixed wall time** the two are level. 45 memory rounds take 793 s against 1,066 s for 30 full rounds and land 17 log units below them — within the round-to-round oscillation of these unconverged runs, which swings 55 log units between consecutive iterations.
- The schedules agree move for move for the first five rounds at `ncov/20000`; in round 6 the full round takes 24 moves and the memory round 23. That one move is the heuristic's cost, and it is the measurement behind the warning above.

So the gain at scale is in time rather than in likelihood, and it is real only because the cap, not convergence, is what ends these runs. The right way to spend it is more rounds, which is the subject of [kb/issues/M-optimize-regraft-radius-and-iteration-cap-leave-likelihood-on-the-table.md](../issues/M-optimize-regraft-radius-and-iteration-cap-leave-likelihood-on-the-table.md).

## What this does not address

The proposal's other three axes are untouched: the neighbourhood is still measured in edges rather than divergence (A), the schedule is still an outward walk rather than a climb and descent (B), and candidates are still generated and judged by likelihood rather than generated by parsimony (C). The remaining factor against CMAPLE at `ncov/5000` is 216 s against 15 s, down from 312 s.
