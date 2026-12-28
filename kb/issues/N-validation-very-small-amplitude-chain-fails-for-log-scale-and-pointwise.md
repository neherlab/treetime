# Validation case `very_small_amplitude_chain` fails for the log-scale and pointwise multiplication

The case `very_small_amplitude_chain` of the suite `mult-gaussian-chain` in `treetime-validation` fails for the multiplication algorithms `log-scale` and `pointwise`. The console of `just example validation_test` shows a failure row for each of them, with `FAILED` in place of every metric:

```
| !! | log-scale                 | very_small_amplitude_chain     |      0.6 |     FAILED |   FAILED |    FAILED |
| !! | pointwise                 | very_small_amplitude_chain     |      0.8 |     FAILED |   FAILED |    FAILED |
```

The failure shows on `rust` at `75b0e10` (Mon 28 Dec 2026) and after the changes that followed it, with the default selection of the example (`--slowness 0.5`, which includes the case). The case multiplies 40 Gaussians with mean 0, standard deviation 1 and amplitude 0.001 on 201 points over $[-5, 5]$ ([packages/treetime-analytical/src/validation/cases/gaussian_chain_multiplication.rs#L207-L216](../../packages/treetime-analytical/src/validation/cases/gaussian_chain_multiplication.rs#L207-L216)). Its description names the purpose: severe underflow stress that requires robust log-scale handling. A failure row means that `fn run_chain_multiplication_test()` returned an error ([packages/treetime-validation/src/testing/runners/multiplication.rs#L116-L170](../../packages/treetime-validation/src/testing/runners/multiplication.rs#L116-L170)): the product of `MultiplyAlgo::multiply_many`, the analytical product, or the metrics of `ValidationMetrics::new` failed. So the suite reports no result for the underflow behavior that the case was written to test.

> [!IMPORTANT]
> **Investigation required.** The error of each failed run and its source. Evidence to collect: the error summary that `fn ValidationConsole::print_error_summary()` prints for the suite ([packages/treetime-validation/src/testing/console/console.rs#L250](../../packages/treetime-validation/src/testing/console/console.rs#L250)), from `just example validation_test --test-suites mult-gaussian-chain --test-cases very_small_amplitude_chain`; whether the `aggressive` algorithm passes the case; and which step fails: the product, the analytical reference, or a metric of values that underflow to zero far from the peak ($(10^{-3} e^{-x^2/2})^{40}$ is below the smallest subnormal double near $x = \pm 5$).

## Fix direction

Depends on the investigation. A defect of an algorithm gets its fix in `packages/treetime-ops/src/multiplication.rs`; a reference or metric that cannot handle values that underflow to zero gets its fix in the validation harness. In both cases, the case keeps its parameters, because the underflow is what it tests.

## Validation

`very_small_amplitude_chain` reports every metric for `log-scale` and `pointwise`.
