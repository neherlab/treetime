# Separate transition, propagation and fitting costs

[SPR fitting](../../packages/treetime/src/partition/marginal/sparse/placement.rs) evaluates many rows per trial. The cost of constructing transition matrices, applying them to rows, and combining fixed factors varies with the number of varying arms.

> [!IMPORTANT]
> **Investigation required.** Use [experiment D](../proposals/sparse-likelihood-primitives.md#d-transition-and-objective-arithmetic) to compare generic and four-state propagation in both orientations. For the fixed-product experiment include preparation cost, scratch space, trials per fit and time to the same optimum. Include RSV A and short rejected fits.

Check objective values at identical lengths and accepted gains after fitting. Measure the incremental cost of returning a gradient with the objective before considering a solver change. Compare derivatives with finite differences, including zero-length boundaries.

Preserve [range multiplicities](../proposals/sparse-likelihood-primitives.md#ranges-must-stay-sparse) in every trial, including derivative and generic paths. Propagate each shared row once per required transition.

## Fixed-arm products, measured 2026-12-30

A local variant at `eb39639d5` multiplied each row's arms that a ridge search does not vary into one product per row before the search. Each trial then multiplied only the two varying arms. It also replaced the `ndarray` temporaries of `rows_log_lh` with loops over reused buffers. Moves and final log-likelihoods were unchanged. Single-worker searches with `bench.sh`:

| Dataset | Baseline | Fixed-arm products |
| --- | ---: | ---: |
| Ebola 362 | 7.0 s | 7.0 s |
| RSV A 1,000 | 37.2 s | 41.1 s |
| SARS-CoV-2 500 | 24.4 s | 26.1 s |

The variant was reverted. In an RSV profile, the objective fell from 31% to 25% of samples and fitting stayed at about 45%. A row has three arms and a ridge search varies two of them, so a fixed product saves at most one of three four-state matrix-vector products per row and trial. Most of the remaining time was the product loop itself, which was slower than the `ndarray` version. The cost is two propagations per row and trial. Fewer trials per fit, or a gradient returned with the objective, would act on it. A fixed product does not.
