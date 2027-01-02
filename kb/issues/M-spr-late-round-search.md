# Measure the effect of local-first SPR rounds end to end

[Refined::round_near](../../packages/treetime/src/partition/marginal/sparse/rounds.rs) searches all prunes at the start of each cycle. After acceptance it starts within two edges of the touched nodes and tries the remaining edges if no local move is accepted. The [optimizer](../../packages/treetime/src/optimize/run_loop.rs) resets the region between cycles. The distant-move fallback has a regression test in [test_placement_dense.rs](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_placement_dense.rs).

> [!IMPORTANT]
> **Investigation required.** Compare this policy with full scans every round, keeping caches, sibling deduplication and fitting identical. Use one thread and matching seeds on SARS-CoV-2, mpox, Ebola and RSV A. Report wall time, fallback frequency, accepted batches and final likelihood. Include a distant move that becomes favourable after a rate update.

## Evidence before implementation

At `3e03a8b68`, `packages/treetime/src/partition/marginal/sparse/rounds.rs::candidates` scans every edge on every round. In the [500-tip run](../reports/2026-12-29-spr-review.md#search-cost), two empty rounds cost 32.4 s of 88.0 s of search. A round that found just one candidate cost another 9.3 s. The [earlier measurements](../reports/2026-12-29-spr-rounds.md) show this also on two smaller datasets.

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
