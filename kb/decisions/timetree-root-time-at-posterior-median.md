# The root's time is committed at its posterior median

The forward pass uses the posterior median for a non-leaf root. The clock fit uses this time unless the root has a date constraint. The lineage counts and coalescent timescale use posterior survival functions where available.

**Type**: Intentional divergence from v0, which commits every node at its posterior peak.

**v1 location**: `fn propagate_distributions_forward_on_graph` in [`forward_pass.rs`](../../packages/treetime/src/timetree/inference/forward_pass.rs), with `fn posterior_median` in [`max_posterior_region.rs`](../../packages/treetime/src/timetree/max_posterior_region.rs).

The median is the quantile 0.5 of the mass model of the posterior, which counts the mass of the tail laws beyond the grid ([timetree-posterior-statistics-count-tail-mass.md](timetree-posterior-statistics-count-tail-mass.md)).

## Why

An undated root can have a broad posterior because its child branches and any coalescent prior constrain it. When it has two close peaks, the peak moves from one to the other between rounds, and the reconstruction and the clock fit follow, which pushes it back. With the lineage counts rebuilt once ([timetree-frozen-lineage-counts-for-coalescent-prior.md](timetree-frozen-lineage-counts-for-coalescent-prior.md#one-rebuild-then-frozen)), `data/ebola/20` with `--coalescent opt` flipped its root between 2013.96 and 2014.11 every round while rate and $T_c$ had converged. The median moves continuously with the posterior.

## Results

`data/ebola/20` converges in 7 rounds with `--coalescent opt` and 5 with `--coalescent 2.56y`. On simulated data with the rebuilt lineage counts (10 rounds, 30 sets per cell), the median halves the largest node-time change after round 3 at $L=10^4$, $\mu=3\cdot10^{-4}$ (0.67 to 0.33 years) and the worst root date error at $L=10^3$, $\mu=3\cdot10^{-4}$ (34 to 17 years). Elsewhere it changes little.

## Scope

Other nodes use the peak subject to the parent-time constraint, except that exact dates take precedence. Their posteriors can be narrower, and a median would move them off the maximum of a skewed posterior near a hard branch-length boundary.
