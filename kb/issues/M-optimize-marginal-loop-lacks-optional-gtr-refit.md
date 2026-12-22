# The marginal optimization loop lacks the optional v0 GTR refit

In `packages/legacy/treetime/treetime/treeanc.py`, `optimize_tree_marginal` can infer GTR and repeat reconstruction before each branch update. The standalone loop calls `update_partition_rates` in `packages/treetime/src/optimize/run_loop.rs`. Only timetree calls `update_partition_models` in production.

> [!IMPORTANT]
> **Decision required.** Should standalone optimization offer the v0 refit or keep the initial substitution model? A refit affects branch lengths. Compare inferred and fixed models separately, including shared parameters across partitions.

[kb/proposals/optimize-convergence-and-robustness.md](../proposals/optimize-convergence-and-robustness.md)
