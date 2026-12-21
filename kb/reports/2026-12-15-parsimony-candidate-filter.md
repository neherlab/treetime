# Parsimony as the candidate filter of the regraft walk

This report records step 5 of [kb/proposals/likelihood-spr-refinement.md](../proposals/likelihood-spr-refinement.md): `treetime optimize --regraft-slack K` restricts the regraft walk to the branches that parsimony supports, and computes the likelihood only there. The filter is described in [kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md#the-parsimony-candidate-filter).

## Setup

The setup of [kb/reports/2026-12-15-regraft-rounds-in-the-optimize-loop.md](2026-12-15-regraft-rounds-in-the-optimize-loop.md), unchanged: one native parsimony build per dataset, every arm from that tree, `treetime optimize --no-indels --regraft-radius 2` with the default settings, release build, 12 threads, scored by IQ-TREE 3 with the topology fixed under one GTR+F model per dataset fitted on the dataset's reference tree. The arms differ only in `--regraft-slack`; `full` leaves it out, which is the unfiltered walk of step 4. Round log lines now report the number of places scored, which is how the shares below are measured (the first round of each run; the count drifts by a few percent over the rounds).

## Gain kept and time saved

The gain is the sequence log-likelihood of the arm above the same loop without regraft rounds (`v2noindnone` of the step-4 report). The share is of the full walk's gain.

| Dataset | Arm | Places per round | treetime log-likelihood | Gain | Share | Time |
|---|---|---|---|---|---|---|
| ebola/362 | full | 11,648 | −36,120.68 | 8.6 | | 3.3 s |
| | slack 0 | 3,607 (31 %) | −36,120.68 | 8.6 | 100 % | 1.9 s |
| | slack 1 | 7,800 (67 %) | −36,120.68 | 8.6 | 100 % | 2.4 s |
| | slack 2 | 9,082 (78 %) | −36,120.68 | 8.6 | 100 % | 2.6 s |
| rsv/a/1000 | full | 11,243 | −230,613.78 | 47.4 | | 10.9 s |
| | slack 0 | 3,605 (32 %) | −230,623.27 | 37.9 | 80 % | 5.2 s |
| | slack 1 | 5,324 (47 %) | −230,623.15 | 38.0 | 80 % | 6.0 s |
| | slack 2 | 6,467 (58 %) | −230,620.85 | 40.3 | 85 % | 7.6 s |
| mpox/clade-ii/2000 | full | 348,838 | −323,139.58 | 102.1 | | 898 s |
| | slack 0 | 110,776 (32 %) | −323,143.99 | 97.7 | 96 % | 468 s |
| | slack 1 | 249,489 (72 %) | −323,139.58 | 102.1 | 100 % | 708 s |
| | slack 2 | 293,262 (84 %) | −323,139.58 | 102.1 | 100 % | 784 s |
| sc2/5100 | full | 213,819 | −299,914.31 | 439.9 | | 175 s |
| | slack 0 | 53,772 (25 %) | −300,022.72 | 331.5 | 75 % | 74 s |
| | slack 1 | 131,181 (61 %) | −299,921.87 | 432.3 | 98 % | 119 s |
| | slack 2 | 168,264 (79 %) | −299,917.58 | 436.6 | 99 % | 133 s |

IQ-TREE under the fixed model, on the same trees:

| Dataset | full | slack 0 | slack 1 | slack 2 |
|---|---|---|---|---|
| ebola/362 | −36,120.96 | −36,120.96 | −36,120.96 | −36,120.96 |
| rsv/a/1000 | −230,617.39 | −230,627.15 | −230,626.88 | −230,624.52 |
| mpox/clade-ii/2000 | −323,166.81 | −323,171.19 | −323,166.81 | −323,166.81 |
| sc2/5100 | −301,418.41 | −301,520.19 | −301,428.53 | −301,423.73 |

Every difference of the table above is confirmed: the arms that reach the full walk's likelihood in treetime reach it in IQ-TREE as well, and the shortfalls are of the same size in both.

On mpox at slack 1 and 2 the rounds are identical to the full walk's, move for move and gain for gain; on ebola every slack gives the same tree, and slack 0 reaches it through rounds that differ (12.4 rather than 14.2 log units in the first round). Where an arm falls short, it is not that the filter mis-scores a place but that the round takes a different, slightly worse move and the search goes elsewhere: rsv at slack 2 ran six rounds against the full walk's five and still ended 7.1 below it (7.07 in treetime, 7.13 in IQ-TREE).

## What the filter does not save

The time falls more slowly than the number of places: sc2 at slack 0 scores a quarter of the places in 42 % of the time, mpox a third of the places in 52 %. A round pays for the pre-walk, for the messages it propagates along the paths that lead to a candidate, and for the leave-one-out products at the nodes on those paths, none of which the place count measures. The pre-walk itself is cheap: it crosses the same edges as the likelihood walk but touches only their substitution lists. The remainder was not decomposed; `dev/profile` needs `perf_event_paranoid` lowered, which the VM did not allow.

## Recommendation

Slack 1 on the low-diversity targets: mpox keeps all of the gain at 79 % of the time, sc2 98 % at 68 %. Slack 0 is too tight except on ebola, which is small enough that its best places are rarely more than the best parsimony place. On rsv, the most diverse of the four, every slack loses 15 to 20 % of the gain, which matches the filter being aimed at low-diversity data: when the subtree differs from its surroundings at many sites, the parsimony cost orders the places less sharply and the likelihood optimum is further from the parsimony optimum.

The option is off by default: without it the walk is unchanged, and the output on ebola/362 is byte-identical to the binary of the step-4 report.

## Corrections

Mon 21 Dec 2026: the shortfall of rsv at slack 2 was given as 2.9; the tables give 7.07 in treetime (-230,620.85 against -230,613.78) and 7.13 in IQ-TREE (-230,624.52 against -230,617.39). The measured values are unchanged.
