# Fold temporary log tables before dividing out targets at wide nodes

The [profile folding review](../reports/2026-12-29-spr-group-folding.md) found 20.4 million group evaluations in target divisions in a sample of one mpox round. Only 25,513 groups survived those divisions. A prototype cut sampled search time from 34.9 to 6.8 seconds by reducing tables in the temporary log product. It did not change the folding tolerances.

In `packages/treetime/src/partition/marginal/sparse/placement.rs::Walk::visit`, compact the temporary full product once after the explicit rows have been handled and before the loop over target arms. Restrict the optimization to that product and its known single-division consumers. Retain the original log-likelihood, add multiplicities to the appropriate default rows, and rebuild the range index. Keep the existing path for small products. Measure the crossover.

For a conservative first version, merge only when every keyed row equals its default or the [division bound](../reports/2026-12-29-spr-group-folding.md#where-folding-is-safe) guarantees the same winning entry and normalization at every target. Check for a **unique** zero log entry and finite inputs. The bound must cover every possible divisor row, including explicit rows, defaults, ranged rows and the missing identity. Exact table interning is a separate fallback for nonsaturated groups. Leave stored forward messages and output layouts alone.

> [!IMPORTANT]
> **Investigation required.** The probe validates a small number of winning scores. Verify every divided row and normalization against ordinary division before changing production behaviour. Include a case just inside and outside the bound, an alternative state recovered by division, a zero divisor, ambiguous sites, an indel and mixed rates. Check how regrouping affects later folding decisions and gain ordering near the threshold.

Compare with the existing dense placement and rebuild tests, both directions of traversal, and randomized wide nodes. Time matched single-thread searches on mpox and SARS-CoV-2, including low-degree trees. Record table and interval counts, accepted batches, recomputed gains and end-to-end time. Keep an unmodified comparison path in tests.
