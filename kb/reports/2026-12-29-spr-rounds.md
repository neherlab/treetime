# SPR rounds on parsimony trees: gain, interactions, cost

2026-12-29, branch `sparse-spr`, on the selection and rounds of [spr-move-selection.md](../proposals/spr-move-selection.md) (`rounds.rs`, test-only).

The [headroom report](2026-12-29-spr-headroom.md) measured how far our parsimony tree is from IQ-TREE's search. This report measures what the rebuilt SPR rounds recover, how much compatible moves interact, and where the time goes.

## Setup

- **Trees:** the parsimony trees of the headroom report with branch lengths already fitted by `treetime optimize --model jc69 --no-indels --tolerance 0.01` (the `pars` rows there). ebola/362 has 362 tips; rsv/a/1000 has 1000.
- **Model:** JC69, one partition, sparse, default folding (relative 1e-3, absolute 1e-9). The first pass reproduces the headroom numbers exactly: −37032.821 and −248840.472.
- **Rounds:** radius 10, slack 0, shortlist 3, margin 0, tolerance 1e-3. `min_gain` is 0.1 unless stated. Gain is a move's fitted log-likelihood minus that of the current tree.
- **Schedule:** cycles of rounds until a round accepts nothing, then a branch-length fit by `treetime optimize` with `--no-collapse-short-branches --no-merge-shared-mutations --no-hoist-reversions`, until a cycle's rounds accept nothing.
- **Measurement code:** the ignored tests in `__tests__/test_rounds_data.rs`, run with `SPR_DIR`: `measure_rounds_on_data`, `measure_interactions_on_data` and `measure_schedule_on_data`.

## Gain

| dataset | start | end | IQ-TREE (`iqdef`) | gain | from rounds | from fits |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| ebola, `min_gain` 0.1 | −37032.821 | −37030.318 | −37023.574 | 2.503 | 2.475 | 0.028 |
| ebola, `min_gain` 0.001 | −37032.821 | **−37021.934** | −37023.574 | **10.888** | 10.883 | 0.004 |
| rsv, `min_gain` 0.1 | −248840.472 | **−248818.674** | −248820.918 | **21.798** | 21.461 | 0.337 |

- **Both refined trees beat IQ-TREE's tree:** ebola by 1.64 log units, rsv by 2.24, all scored the same way.
- **ebola needs a low `min_gain`.** At 0.1, one round of two moves gains 2.475 and the next round finds nothing; radius 1000 and slack 2 give the same result. At 0.001, the first round takes four moves worth 2.596, including two below 0.1. The second round then finds a pair of moves worth 8.258. A move too small for the old threshold opened a large one.
- **rsv** gains 18.921 from 12 moves in the first round, then 1.553 from 3. After the branch-length fit, the second cycle finds one more move worth 0.987.
- **Branch-length fits between cycles add little:** 0.004 to 0.337.
- **The fitted stay never mattered.** At the start of every cycle, fitting the stay of each subtree with a candidate gained at most 0.000 log units. It would never have changed an acceptance, which supports measuring gain against the current tree alone.

## Batches and interactions

Every batch realised its predicted gain to three decimals, including the 12-move batch on rsv. The fallback never ran.

Rejections in the first rounds at `min_gain` 0.1:

| | subtree already moving | shared endpoint | nested |
| --- | ---: | ---: | ---: |
| ebola | 2 (0.45) | 3 (1.90) | 0 |
| rsv | 1 (3.86) | 13 (18.53) | 3 (0.86) |

The figure in parentheses is the summed gain of the rejected candidates. No candidate was rejected for an interior node alone. Most rejected gain belongs to alternatives of moves already taken, which later rounds pick up when they still gain.

**Pairwise interaction.** For the 30 best places of different subtrees, whatever their gain, every compatible pair was applied together. The interaction is I = ℓ_ij − ℓ_0 − Δℓ_i − Δℓ_j, with each move's gain realised alone:

| | pairs | footprints 1 edge apart | largest abs(I) |
| --- | ---: | ---: | ---: |
| ebola | 381 | 17 | 2e-6 |
| rsv | 408 | 0 (nearest: 2 edges) | 5e-6 |

That is the size of the folding error at every distance, in edges, branch length or events. On these trees, compatible moves are additive. A margin buys nothing, and the halving fallback is a safeguard that did not trigger. The Zika86 interaction of the removed implementation (8 moves, 5.1 log units) came from a much more diverse tree after random moves, and these data do not reproduce it.

**Prediction error of single moves** under default folding: at most 3.5e-8 on ebola and 7.6e-6 on rsv. A tolerance of 1e-4 would be safe here; 1e-3 is generous.

## Cost

| | search per round | batch and pass | first pass |
| --- | ---: | ---: | ---: |
| ebola | 14–20 s | 0.15 s | 0.14 s |
| rsv | 70–80 s | 0.7 s | 0.8 s |

All times are on one thread. The search costs about 100 times the pass, and **a round that finds nothing costs as much as one that does**. Such empty rounds were 3 of the 6 rsv rounds and 2 of the 5 ebola rounds at `min_gain` 0.001. At slack 0 every subtree has a cheapest place, so every subtree runs:

1. the parsimony walk over the radius;
2. three message walks along the paths to its candidates: scores at the starting lengths, rows of the shortlist, and scores at the fitted lengths.

The three message walks rebuild the same frames, propagations and outside products. Slack 2 made a round about 40 % slower on ebola and changed nothing.

## What it means

- The selection does its job: greedy compatible batches, accepted at their predicted gain, reach and pass IQ-TREE's likelihood on both datasets.
- `min_gain` should be low, around 1e-3: on ebola a small move unlocks a large one. The default of 0.1 from the removed implementation is too high.
- Interactions don't call for a margin or a different acceptance rule on these data. The fallback stays as a guarantee.
- **The search cost is what to work on next.** Profile one round to split it between the parsimony walk and the message walks. Then:
  - avoid rebuilding the same outside messages three times;
  - in later rounds, re-search only the subtrees near the last round's footprints, as the proposal's "later" section describes.

## Open

- rsv at `min_gain` 0.001, not run.
- mpox, Lassa and sc2, not run; the search cost makes them slow at present.
- The rollback memory: the round keeps the original partitions and works on copies, which doubles their memory. Not measured.
