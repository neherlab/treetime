# SPR rounds on parsimony trees: gain, interactions, cost

2026-12-29, branch `sparse-spr`, on the selection and rounds of [spr-move-selection.md](https://github.com/neherlab/treetime/blob/82ac392bed0aba6d56970108f5b9b1998535f371/kb/proposals/spr-move-selection.md) (`rounds.rs`, test-only).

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

## Where the search goes, and a cheaper fit

A `perf --call-graph lbr` profile of one ebola round, taken before the changes below, splits the search like this:

| part | share of samples |
| --- | ---: |
| fitting the lengths of shortlisted places (`fit_lengths`) | 69 % |
| … of which ridge steps (Brent on the split of a pair of arms, each evaluation re-scoring every row) | 54 % |
| message walks (`scored_at`) | 25 % |
| parsimony walk | 1.2 % |

So the fits cost most, not the repeated message walks. The per-arm solves use the same objective as `optimize`, with coefficients in the rate eigenbasis computed once. The ridge steps don't: every evaluation runs `expQt` and three mat-vecs per row. A round fitted about 2,000 places on ebola to find 7 that gain, each to convergence (20 rounds, 1e-9, ridge tolerance 1e-6).

There are three levers: how many places are fitted, how precisely, and how cheap the objective is.

- **Fewer fits by starting score: no.** Fitting can lift a place far above its score at the parsimony split: on rsv one went from −61.4 to −0.001, and a place that ended up gaining started at −26.6. A cut on the starting score would lose real moves (`measure_fit_lift_on_data`).
- **Looser fits: yes.** The search now fits with at most 4 rounds, 1e-4 per round and 1e-3 on the ridge split (`FitSettings` in `RoundSettings::search`).
- **Attaching at a node.** Where the parsimony split puts no change on one arm, the place attaches at a node. Shortlisted places that attach at the same node give one tree at their starting lengths, and only the best of them is fitted. That is 902 of 1478 shortlisted places on ebola and 1813 of 3970 on rsv. The kept place gets:
  1. a fit of its pendant;
  2. the slope of sliding the attachment from the node into its edge, the derivative by the growing arm less that by the shrinking one;
  3. if the slope is positive, a full fit of all three lengths (41 places on ebola, 181 on rsv); otherwise it keeps the pendant alone.

  A first version tested whether to open the zero arm by fitting that arm alone. That lengthens the whole edge, so the arm almost never opened.
- **A cheaper ridge objective** (16 coefficients per row for a pair of arms) was not needed: after the changes above the ridge steps are a few percent of a round.

Results at `min_gain` 0.001, with timings of three runs at a time, so comparable only with each other:

| | ebola search per round | ebola rounds | rsv search per round | rsv rounds | rsv schedule end |
| --- | ---: | ---: | ---: | ---: | ---: |
| precise fits | 12–15 s | 10.883 | 69–76 s | 20.544 | |
| loose fits, slope, edge fitted at every place, no merging | 6.5 s | 10.883 | 33–36 s | 20.544 | −248818.626 |
| **loose fits, slope, merging** (built) | **4.1 s** | **10.883** | **20–23 s** | 20.514 | **−248818.625** |

The 0.03 the built version leaves in the rsv rounds is the length of the edge next to a place kept at its node: the subtree joined at the node changes that edge's best length, and the shortcut keeps it. The branch-length fit after the first cycle recovers it: it gains 0.343 against 0.311. Against a precise full fit, places kept at their node fall short by up to 2.4 log units on ebola and 15.6 on rsv. All of those places lie well below the current tree, and none would pass `min_gain` (`measure_zero_arms_on_data`).

Not checked: what the places merged into another at a node would score if fitted on their own edge. Fitted separately, in the version without merging, none crossed `min_gain`. But a merged place whose edge has length 0 can gain much once that edge opens: one rsv place gained 40 log units on its unfitted score.

After the changes, a round is about 70 % message walks and 13 % fits. The message walks are now the larger cost.

## Two more ideas, measured and set aside

After the cheaper fit, about 70 % of a round is message walks: three per subtree, along the paths to its places (scores at the starting lengths, rows of the shortlist, scores at the fitted lengths), each rebuilding vertex products. Two ways to cut that were tried and reverted.

**One walk, scores from rows.** Gather rows for every place within slack in one walk; rank, fit and score from the rows. Scores from rows match the walk's to 6e-14, but the round got only 12 % cheaper. Scoring rows needs `expQt` and dense row algebra per place, where the walk worked in the ranged sparse form; and rows for every place cost most of what scoring them did. It also left two scoring paths, so it was reverted.

**Stored messages past convergence.** The messages of the pruned tree differ from the stored messages of the full tree only near the pruning location. Once the carried message on an edge has the stored shape, every message beyond it does too. Every place beyond then scores as with the stored messages plus one constant per subtree. That constant is ΔLH = ℓ(pruned tree) − ℓ(full tree), since the stored messages count the subtree's evidence at its old place once more. A walk can test each message it builds against the stored one and stop carrying it once it converges; the test costs a comparison, not a product.

Measured, on the largest difference of normalised profiles of a carried message from the stored one (ebola / rsv, distance 0 is the old parent):

| distance | ebola, slack 0: places, messages converged | rsv, slack 0: places, messages converged | ebola, slack 2: places, converged | rsv, slack 2: places, converged |
| --- | --- | --- | --- | --- |
| 0 | 3011, 78 % | 1833, 27 % | 3031, 77 % | 1946, 28 % |
| 1 | 993, 80 % | 2806, 23 % | 5838, 86 % | 4507, 38 % |
| 2 | 48, 78 % | 175, 60 % | 4907, 86 % | 1936, 63 % |
| 3+ | 27, 100 % | 56, 80–100 % | 1337, 86–100 % | 641, 83–100 % |

On ebola, a message either has the stored shape already at the old parent or differs completely at a few sites (a profile that flips state, or a definite state that becomes flat because only the subtree had data there). On rsv the differences fade over 2–5 edges.

What we learned building it:

- **What the test compares.** An exact relative test never passes on real data. Entries like 1e-47 against 1e-52 next to a 1.0 fail it, though they wash out once a later use propagates the message across a branch of at least the shortest length. The test should compare each entry relative to itself plus that propagation floor. Summed over sites, ranges at their length, that bounds the score error of every place beyond.
- **The constant can't be read off `log_lh`.** The difference of the messages' `log_lh` was off from the true constant by the same 128.918 in every ebola subtree, about 93 no-data sites times log 4: the stored and carried messages count no-data sites differently. Taking the constant as a score difference at the converged edge brought the error from about 100 log units to 1e-3. Computing ΔLH once per subtree, from ℓ(pruned) and ℓ(full), is the clean way and was not built.
- **Open errors.** With the floored bound at a budget of 1e-4, converged places in some subtrees were all off by the same 1.2e-3 on ebola (the constant, measured at the converged edge), and one rsv place by 0.447 (not found).
- **No gain at slack 0.** Nearly every place lies 0–1 edges from the old parent, before convergence. With a strict test, rounds on ebola and rsv took the same time with and without convergence.

It would pay where the search reaches further, at slack 2 or more, where most extra places lie beyond convergence. The same convergence test could also tell which stored messages stay valid after a round's moves.

Slack 2 also found more on rsv: 22.119 from the rounds against 20.514 at slack 0, at about 1.3 times the round time.


- The selection does its job: greedy compatible batches, accepted at their predicted gain, reach and pass IQ-TREE's likelihood on both datasets.
- `min_gain` should be low, around 1e-3: on ebola a small move unlocks a large one. The default of 0.1 from the removed implementation is too high.
- Interactions don't call for a margin or a different acceptance rule on these data. The fallback stays as a guarantee.
- **The search cost is what to work on next.** Loose fits and attaching at nodes cut it 3–4 times. Next:
  - avoid rebuilding the same outside messages in the three message walks, now the larger cost;
  - in later rounds, re-search only the subtrees near the last round's footprints, as the proposal's "later" section describes. Empty rounds still cost a full search.

## Open

- rsv at `min_gain` 0.001 with the schedule: −248818.625, past IQ-TREE's −248820.918 by 2.29.
- A shortlist of the 3 best distinct nodes, with the slope into every edge of each, would give each subtree three real alternatives. The shortlist of 3 places often sits around a single node.
- mpox, Lassa and sc2, not run; the search cost makes them slow at present.
- The rollback memory: the round keeps the original partitions and works on copies, which doubles their memory. Not measured.
