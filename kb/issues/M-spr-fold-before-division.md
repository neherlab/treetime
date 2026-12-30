# Verify the saturation fold of the full product with indels and mixed rates

`packages/treetime/src/partition/marginal/sparse/placement.rs::Walk::visit` folds the temporary full product at wide nodes in two ways. It interns identical tables (`3cf73a090`). It also folds tables whose rows are all saturated by the [division bound](../reports/2026-12-29-spr-group-folding.md#where-folding-is-safe) into the default (`9dc14c193`). An mpox_500 round went from 248 to 23.5 seconds of search, with the same candidates and gains. See [the fixes of the review](../reports/2026-12-30-spr-review-fixes.md#the-folds-of-the-full-product).

`test_folding_saturated_tables_of_a_wide_product_changes_no_score` compares every score with the plain division and with no division. It uses a star of 150 leaves under jc69, with N runs and no indels. The bound itself is tested inside, on and outside its edge, with a winner that is not exactly zero, and with a zero divisor.

> [!IMPORTANT]
> **Investigation required.** Repeat the comparison on wide nodes with indels, a nonuniform model and mixed site rates. Also run a case where division recovers an alternative state just outside the bound. Whether the dense placement tests ever reach a saturated table has not been measured.
