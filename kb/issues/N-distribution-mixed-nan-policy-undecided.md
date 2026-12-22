# Mixed-NaN distribution semantics are undefined

> [!IMPORTANT]
> **Decision required.** Reject invalid costs or define how missing samples affect each operation. For costs `[0, NaN, 2]` at positions 0, 1 and 2, v0 replaces the middle cost with `1e10` before finding the minimum [packages/legacy/treetime/treetime/distribution.py#L199-L212](../../packages/legacy/treetime/treetime/distribution.py#L199-L212). Dropping the sample and interpolating would give 1 there. Both choices give the same peak at 0 but different densities at 1. In v1 the most-likely-time search and re-peaking return errors. A peak comparison alone cannot validate a missing-sample policy.

Sampled distributions can contain both finite values and `NaN`, but the distribution API does not define whether `NaN` means an invalid likelihood, a missing sample, or a value to ignore. Mass profiling, normalization, re-peaking and the most-likely-time search reject `NaN` with an error, while construction and some reductions accept it, so the same distribution passes some operations and fails others.

## Evidence

- `fn neglog_function_normalize()` [packages/treetime-distribution/src/distribution_core/distribution.rs#L212](../../packages/treetime-distribution/src/distribution_core/distribution.rs#L212) reports an error when the minimum reduction meets `NaN`, and `fn neglog_peak()` [packages/treetime-distribution/src/distribution_core/distribution.rs#L237](../../packages/treetime-distribution/src/distribution_core/distribution.rs#L237) reports an error for a `NaN` or `-inf` peak. A peak of `+inf` (zero probability everywhere) normalizes to `Distribution::Empty`.
- `fn DistributionFunction.repeak()` [packages/treetime-distribution/src/distribution_core/function.rs#L250](../../packages/treetime-distribution/src/distribution_core/function.rs#L250) reports an error when the stored values contain `NaN`, and `fn defined_amplitude()` [packages/treetime-distribution/src/distribution_core/distribution.rs#L230](../../packages/treetime-distribution/src/distribution_core/distribution.rs#L230) for a `NaN` point or range amplitude; zero probability everywhere re-peaks to `Distribution::Empty`.
- `fn DistributionFunction.likely_time()` [packages/treetime-distribution/src/distribution_core/function.rs#L212](../../packages/treetime-distribution/src/distribution_core/function.rs#L212) reports an error when the values contain `NaN`.
- `DistributionFunction` construction accepts `NaN` ordinates (the constructors [packages/treetime-distribution/src/distribution_core/function.rs#L21-L29](../../packages/treetime-distribution/src/distribution_core/function.rs#L21-L29)), so a `NaN` sample is detected only when one of these operations runs, far from where it was produced.

### NaN propagation through combined negative-log values

`fn GridFn::y_min()` [packages/treetime-grid/src/grid_fn.rs#L112-L119](../../packages/treetime-grid/src/grid_fn.rs#L112-L119) keeps the second operand when a comparison is unordered. For `[0, NaN, 2]` it returns 2. `fn MassProfile::new()` [packages/treetime-distribution/src/distribution_ops/mass_profile.rs#L37-L38](../../packages/treetime-distribution/src/distribution_ops/mass_profile.rs#L37-L38) rejects the same samples.

## Decision axes

### Meaning of `NaN` in sampled values

- **Reject any `NaN`:** preserves strict likelihood semantics and prevents partial evidence from being silently discarded.
- **Ignore `NaN` when finite samples remain:** supports missing samples, but an ordinary `Array1<f64>` cannot distinguish intentional missingness from numerical failure.
- **Represent missing samples explicitly:** use a mask or typed sample state and reject unmarked `NaN`. This supports incomplete grids without overloading floating-point error values.

Recommendation: reject every `NaN` in the current untyped arrays. Use an explicit representation if missing samples are a required domain feature.

### Enforcement boundary

- **Validate during `DistributionFunction` construction:** invalid states cannot enter the distribution API, and every downstream reduction shares one policy.
- **Validate in each reduction and conversion:** different operations can adopt different semantics, but the same distribution may be accepted by one operation and rejected by another.

Recommendation: validate during construction. Constructors are the boundary where unstructured samples become a valid distribution.

## Recommendation

Reject every `NaN` during construction unless the application requires missing samples; in that case, represent missingness explicitly and still enforce the contract during construction. Implementation waits until the missing-sample requirement and representation are approved.
