# `mean_by_key` can overflow the integer sum or truncate the mean

## Summary

`MeanByKey::mean_by_key` in `packages/treetime-utils/src/iterator/mean_by_key.rs` returns an error for empty input and for a count that does not fit the key type.

- **Integer sums can overflow**: [packages/treetime-utils/src/iterator/mean_by_key.rs#L13](../../packages/treetime-utils/src/iterator/mean_by_key.rs#L13) adds in the key type before it divides. For two `100_i8` keys, the mean fits in `i8` but the sum of 200 does not. Overflow checks cause a panic; wrapping arithmetic gives a sum of -56 and a mean of -28
- **Integer means truncate**: for integer key types the division truncates, so the mean of `1..=1000` is `500` instead of `500.5`

## Current callers

The only production callers are in `packages/treetime-validation/src/testing/console/console_metrics.rs`. They use `f64` keys over groups that are non-empty by construction, so neither problem affects current output.

## Open question

> [!IMPORTANT]
> **Decision required.** The contract of `mean_by_key()` is undefined for integer keys whose mean has a fractional part. No current caller depends on it, so the choice is free. Options:
>
> - **Restrict to floating-point keys**: remove integer support, so truncation cannot occur
> - **Keep the current contract**: define overflow handling and document truncation

## Proposed implementation plan

The plan depends on the open decision; each option concerns `MeanByKey::mean_by_key()` in `packages/treetime-utils/src/iterator/mean_by_key.rs`, its tests in `packages/treetime-utils/src/iterator/__tests__/test_mean_by_key.rs`, and the callers in `packages/treetime-validation/src/testing/console/console_metrics.rs`.

- **Restrict to floating-point keys**: bound `U: Float` (`num_traits`), convert the count with `NumCast` and propagate a failure; replace the integer test cases with `f64` cases, `1..=1000` as `f64` -> `500.5` (oracle: (1 + 1000) / 2)
- **Keep the current contract**: check the sum for overflow, test two `100_i8` keys, document truncation toward zero and check a fractional mean such as `[1, 2]` returning `1`

Validate with `just test-rs -E 'package(treetime-utils)'` and `-E 'package(treetime-validation)'`.
