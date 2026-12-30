# Reduce repeated full searches late in an SPR cycle

At `3e03a8b68`, `packages/treetime/src/partition/marginal/sparse/rounds.rs::candidates` scans every edge on every round. In the [500-tip run](../reports/2026-12-29-spr-review.md#search-cost), two empty rounds cost 32.4 s of 88.0 s of search. A round that found just one candidate cost another 9.3 s. The [earlier measurements](../reports/2026-12-29-spr-rounds.md) show this also on two smaller datasets.

Try searching prunes around the last accepted footprints first within a cycle. Refresh candidate scores on the current messages. Require a full scan before declaring convergence, reset after any global branch or rate fit, and keep the full first round. A remote subtree can become competitive after a move. A full final scan alone does not guarantee the same sequence of batches.

Measured on 2026-12-30 with `measure_local_search_on_data` (rounds at fixed branch lengths, radius 10, slack 0): in every round after the first, the candidates of the full scan were classified by the distance of their prune edge from the ends of the pruned and target edges of the moves the round before accepted.

| Dataset, round (from 0) | Prunes within 2 | Chosen gain within 2 | Full chosen gain | Best within 2 |
| --- | ---: | ---: | ---: | --- |
| ebola_362, 1 | 92 of 516 | 8.257 | 8.257 | yes |
| ebola_362, 2 | 55 of 517 | 0 | 0.030 | no (within 5) |
| rsv_a_1000, 1 | 320 of 1,724 | 1.012 | 1.564 | yes |
| ncov_500, 1 | 164 of 696 | 17.206 | 17.206 | yes |
| ncov_500, 2 | 156 of 697 | 0.683 | 6.939 | no (beyond 5) |
| ncov_500, 3 to 9 | 17 to 163 of about 700 | 2.516 | 2.578 | in 5 of 7 |

The last empty round of each run found nothing within any distance, as it must. Within two edges of the last moves lie a quarter of the prunes or fewer, and most later gains, but a round can still find its best move far away: ncov_500 round 2 found 6.3 of its 6.9 beyond two edges.

> [!IMPORTANT]
> **Investigation required.** A local-first policy would scan within two edges after each accepted round and fall back to a full scan when that finds nothing. It changes the order of batches, and the far moves above would wait for the next full scan. Measure it end to end on the four datasets, with wall time and final likelihood, before enabling it.

Use one thread and matching seeds on SARS-CoV-2, mpox and the smaller fixtures. Include an example in which a distant move becomes favourable after a rate update and check that the full scan finds it.
