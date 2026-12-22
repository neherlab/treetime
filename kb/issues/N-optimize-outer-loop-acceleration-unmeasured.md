# The effect of outer-loop acceleration is unmeasured

The branch-length updates in `packages/treetime/src/optimize/run_loop.rs` use optional damping. Its zero setting leaves the update unchanged (`packages/treetime/src/optimize/iteration.rs`).

> [!IMPORTANT]
> **Investigation required.** Compare SQUAREM and DAAREM with the unaccelerated loop at a fixed topology. Count objective evaluations, including rejected steps. Check the final likelihood and branch lengths in dense and sparse mode.

> [!IMPORTANT]
> **Decision required.** Keep plain updates with optional damping or support extrapolation? The methods differ in memory use and in how they handle decreases in likelihood.

[kb/proposals/optimize-convergence-and-robustness.md](../proposals/optimize-convergence-and-robustness.md)
