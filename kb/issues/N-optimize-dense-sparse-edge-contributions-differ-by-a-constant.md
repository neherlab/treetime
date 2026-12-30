# Dense and sparse edge contributions differ by a constant log-likelihood

`test_optimize_contribution_dense_sparse_ambiguous_r_value_and_gradient_consistency` in [test_initial_guess_formula.rs](../../packages/treetime/src/optimize/__tests__/test_initial_guess_formula.rs) fails. It compares the edge contributions of a dense and a sparse reconstruction on a four-tip tree with eight sites under JC69. Both are evaluated by [evaluate_partitions](../../packages/treetime/src/optimize/likelihood.rs) at a branch length of 0.1. The test requires the log-likelihood and its derivative to agree to `1e-12`.

The derivatives agree to `2e-15` on every edge. The log-likelihoods differ on every edge by exactly 8 ln 4 = 11.0903549, one ln 4 per site. The sparse value is lower.

| Edge | Dense log-likelihood | Sparse log-likelihood | Derivative, both |
| --- | ---: | ---: | ---: |
| A | −0.83949 | −11.92985 | −7.34659 |
| AB | −1.35698 | −12.44733 | −7.50628 |
| B | −0.88415 | −11.97450 | −7.68791 |
| C | −0.84247 | −11.93283 | −7.70386 |
| CD | −1.72855 | −12.81891 | −7.35606 |
| D | −0.88189 | −11.97224 | −7.68922 |

- **The ambiguous base plays no part.** The same offset appears when the `R` of tip A is replaced by `G`.
- **The fold tolerance plays no part.** The values are the same under the rule before 2026-12-30 (relative `1e-3`, absolute `1e-9`) and under the absolute limit of `1e-8` alone.
- **The failure predates SPR.** It fails the same way at `accd73471`, where `sparse-spr` branched from `sparse-redesign`. The test dates from `dad7198ae` (2026-05-08). When it began to fail has not been bisected.

The coefficients come from `get_coefficients` in [partition/optimize/dense.rs](../../packages/treetime/src/partition/optimize/dense.rs) and [partition/optimize/sparse.rs](../../packages/treetime/src/partition/optimize/sparse.rs). Dense messages carry the equilibrium frequencies and sparse messages do not, as `test_missing_sibling_outside_odds` notes. Under JC69 each frequency is 1/4, which matches the size of the offset. Whether that difference is the cause has not been checked.

A constant offset leaves the branch-length optimum unchanged, since the derivatives agree. No runtime effect is demonstrated.

> [!IMPORTANT]
> **Investigation required.**
> - Find which side matches the tree log-likelihood at the current length, under JC69 and under a nonuniform model. Under a nonuniform model the offset may vary with the site's state.
> - Find any caller that compares the absolute value of an edge contribution with a tree log-likelihood, or across representations. Such callers include acceptance checks, keep-best and reported values. If one exists, the severity rises.
> - Then align the conventions, or have the test compare log-likelihood differences between lengths.
