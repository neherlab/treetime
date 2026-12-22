# RAxML-NG FreeRate normalization can overflow rates to infinity

User-supplied FreeRate category rates and weights in RAxML-NG 2.0.4 can pass both upstream parsing and `build_phylo` patch `0017-rate-category-count.patch` and still overflow a normalized category rate to `+inf` during `Model::init_model_opts()`.

## Mechanism (source trace)

In pinned RAxML-NG `c6e3e1f` (`src/Model.cpp#L852-L872`) with `build_phylo` `db2b92a` (`patches/raxmlng/0017-rate-category-count.patch`):

1. `valid_weights()` verifies that each rate and each weight is finite and non-negative (`v >= 0.0`) and that each vector has a finite positive sum.
2. Weights are normalized by their sum (`w /= sum`, `src/Model.cpp#L857-L858`).
3. The weighted mean rate `sum_weightrates = sum_i(_ratecat_rates[i] * _ratecat_weights[i])` is computed (`#L866-L868`), and patch `0017` rejects `!std::isfinite(sum_weightrates) || sum_weightrates <= 0.`.
4. Each rate is then divided by `sum_weightrates` (`for (auto& r: _ratecat_rates) r /= sum_weightrates`, `#L870-L871`) with no post-division finiteness check.

Whenever the largest rate divided by `sum_weightrates` exceeds IEEE 754 `double` max (`~1.7977e308`), that normalized rate overflows to `+inf` while every pre-division check passes:

- **Zero weight (`GTR+R2{1e300/1e-20}{0/1}`)**: both vectors pass `valid_weights()`. Normalized weights are `{0.0, 1.0}`, so `sum_weightrates = 1e300 * 0.0 + 1e-20 * 1.0 = 1e-20` (finite and positive). Dividing `1e300 / 1e-20` yields `1e320`, which overflows IEEE 754 `double` to `+inf` (`r_1 = 1.0`)
- **Positive weights (`GTR+R2{1e300/1e-20}{1e-160/1e150}`)**: both vectors contain only strictly positive finite numbers and pass `valid_weights()`. Weight normalization divides `1e-160 / 1e150 = 1e-310` (a positive subnormal `double`) and `1e150 / 1e150 = 1.0`. The weighted mean is `sum_weightrates = 1e300 * 1e-310 + 1e-20 * 1.0 = 1e-10` (finite and positive). Dividing `1e300 / 1e-10` yields `1e310`, which overflows IEEE 754 `double` to `+inf` (`r_1 = 1e-10`). An even smaller weight ratio (such as `{1e-175/1e150}`) underflows `w_0` to `0.0`, producing `sum_weightrates = 1e-20` and the same `+inf` overflow

## Archive against TreeTime input rules

- **Archive (`build_phylo` `db2b92a`)**: `shim/raxmlng/tt_raxmlng.cpp` passes the model string to RAxML-NG after checking only that it is non-empty and contains no `@` (`arguments_of()`), and patch `0017` allows zero entries (`v >= 0.0`) as long as at least one entry is positive. Both `GTR+R2{1e300/1e-20}{0/1}` and `GTR+R2{1e300/1e-20}{1e-160/1e150}` pass model parsing
- **TreeTime (`packages/treetime/src/build/library_params/raxml_ng_model.rs`)**: `RaxmlNgRates::validate()` (`#L241-L242`) runs `check_values_above(..., 0.0)` (`packages/treetime/src/build/library_params/input.rs#L46-L51`, `packages/treetime/src/build/params.rs#L364-L378`; schema `min = f64::MIN_POSITIVE` at `raxml_ng_model.rs#L325`, `#L329`). TreeTime therefore rejects `{0/1}` before calling the archive, while positive finite inputs such as `rates: [1e300, 1e-20]` with `weights: [1e-160, 1e150]` pass TreeTime validation and reach the overflow in `Model::init_model_opts()`

> [!IMPORTANT]
> **Investigation required.** The overflow is traced from source and IEEE 754 arithmetic only; no runtime run against the archive or `treetime build` has been executed to record the resulting status and error message during likelihood setup or optimization.

> [!IMPORTANT]
> **Decision required.** Deferred for later; the current integration preserves upstream RAxML-NG behavior without adding extra gatekeeping in TreeTime. Options:
>
> - Keep the current pass-through behavior in TreeTime and patch `0017` as-is for extreme synthetic inputs
> - Check `std::isfinite(r)` after `r /= sum_weightrates` in patch `0017` in a future `build_phylo` release (and report the missing check to RAxML-NG upstream) so overflowing inputs return `TT_STATUS_INVALID_PARAMETERS` in the model stage
> - Add a normalized-rate finiteness check in `RaxmlNgRates::validate()` in TreeTime

## Related

- [M-build-raxmlng-option-interactions-unvalidated.md](M-build-raxmlng-option-interactions-unvalidated.md)
- [kb/reports/tree-builder-library-integration.md](../reports/tree-builder-library-integration.md)
