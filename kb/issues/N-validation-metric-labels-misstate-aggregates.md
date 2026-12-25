# Validation metrics table labels two aggregates wrongly

The "By Algorithm" table of the validation example names two rows after the per-test statistic, not after the aggregate over the test cases. `fn compute_all_metrics()` computes the aggregates [`packages/treetime-validation/src/testing/console/console_metrics.rs`](../../packages/treetime-validation/src/testing/console/console_metrics.rs), and the table labels them [`packages/treetime-validation/src/testing/console/console_tables.rs`](../../packages/treetime-validation/src/testing/console/console_tables.rs):

- "Absolute std dev" shows the maximum of the per-test standard deviations of the pointwise absolute error
- "Relative median" shows the mean of the per-test medians of the pointwise relative error

The other rows name their aggregate, for example "RMSE (max)". A reader compares these two values with the per-test numbers of the verbose output and misreads them.

## Fix direction

Rename the rows to "Absolute std dev (max)" and "Relative median (mean)". The change alters the validation report text, so it needs its own commit.
