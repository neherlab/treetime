# Decimal rounding can panic or leave small numbers in exponent form

`fn float_to_digits()` in [packages/treetime-utils/src/fmt/float.rs](../../packages/treetime-utils/src/fmt/float.rs) passes `max_decimal_digits` to `pretty_dtoa` 0.3.0. With 3 decimal digits and no significant-digit limit:

- `-0.00001` is written as `-1.0e-5`: the limit is not applied to numbers written with an exponent
- `0.0006` panics with "attempt to subtract with overflow" at `pretty_dtoa` `lib.rs:322`. Rounding up after draining every digit underflows `digits.len() - 1` in `release`. With overflow checks off in `dist`, the next line indexes the empty vector
- `0.00049` is written as `0`, as expected

No command sets `NwkWriteOptions::weight_decimal_digits`, so the outputs are not affected yet. The `util-newick` writer rounds to the decimal digits itself before formatting (`fn round_to_decimal_digits()` in [packages/util-newick/src/number.rs](../../packages/util-newick/src/number.rs)).

## Fix direction

Round to the decimal digits before `pretty_dtoa`, as `util-newick` does, and test values below `10^-4` and values that round up to the next digit.

## Proposed implementation plan

1. In `fn float_to_digits()` (`packages/treetime-utils/src/fmt/float.rs`), round the value to `max_decimal_digits` before `pretty_dtoa` and pass no decimal limit to `pretty_dtoa`; follow the rounding of `fn round_to_decimal_digits()` in `packages/util-newick/src/number.rs`
2. Callers that reach the path: `to_decimal_digits()`/`to_digits()` of the trait in `float.rs`. The Newick and Nexus writers pass `weight_decimal_digits` to the `util-newick` writer, which already rounds before `pretty_dtoa`
3. Tests in `packages/treetime-utils/src/fmt/__tests__/` as an `rstest` table with 3 decimal digits: `-0.00001` -> `-0`, `0.0006` -> `0.001`, `0.00049` -> `0`, `0.0995` -> `0.1`, `1.2345` -> `1.234` for the binary64 value just below the decimal midpoint. Oracle: rounding the stored binary64 value to three decimal places and trimming trailing zeros; the `0.0006` case first fails (panic) before the fix
4. Validate with `just test-rs -E 'package(treetime-utils)'` and `-E 'package(treetime-io)'`
