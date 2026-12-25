# Distribution Range accepts invalid supports and amplitudes

> [!IMPORTANT]
> **Decision required.** Validate endpoints and amplitude in a fallible constructor or use a support type that separates intervals from points. Equal endpoints require an explicit choice between a point and an invalid interval: `fn Distribution::function()` rejects two samples with equal costs whose coordinates are not finite or not in increasing order, and passes equal coordinates to the range path [packages/treetime-distribution/src/distribution_core/distribution.rs#L44-L72](../../packages/treetime-distribution/src/distribution_core/distribution.rs#L44-L72).

`Distribution::range()` is infallible and delegates to `DistributionRange::new()`. [`packages/treetime-distribution/src/distribution_core/distribution.rs#L36-L38`](../../packages/treetime-distribution/src/distribution_core/distribution.rs#L36-L38)

`DistributionRange::new()` stores arbitrary endpoints and amplitude without checking ordering, finiteness, or that the amplitude is a cost (finite, or $+\infty$ for zero probability). [`packages/treetime-distribution/src/distribution_core/range.rs#L11-L13`](../../packages/treetime-distribution/src/distribution_core/range.rs#L11-L13)

Reversed supports can flow into operations as if they were empty or partially overlapping. NaN endpoints are more dangerous: `fn f64::min()` and `fn f64::max()` return the non-NaN operand when exactly one operand is NaN [[doc](https://doc.rust-lang.org/std/primitive.f64.html#method.min)], turning an invalid support into a valid-looking intersection and concealing the original numerical failure.

A reversed date range can reach inference. `fn parse_date_range()` [packages/treetime-utils/src/datetime/parse_date.rs#L56-L66](../../packages/treetime-utils/src/datetime/parse_date.rs#L56-L66) parses each endpoint independently and passes both to `fn DateRange::new()` [packages/treetime-utils/src/datetime/date_range.rs#L16-L21](../../packages/treetime-utils/src/datetime/date_range.rs#L16-L21). With the date field `2026-03-16/2026-03-15`, a three-tip run of `timetree --keep-root --sequence-length=1000 --clock-rate=0.1 --seed=42` failed while sending a backward message with spacing `-0.000342465753419674`. The parser can identify the input row. A constructor check also covers ranges that do not come from dates.

## Decision required

Choose one construction contract:

- make range construction fallible and validate finite ordered endpoints plus policy-valid amplitude; or
- introduce a validated support type that distinguishes positive-width intervals from points before constructing a distribution.

Update every direct constructor consistently. Implementation waits until this API decision is approved.
