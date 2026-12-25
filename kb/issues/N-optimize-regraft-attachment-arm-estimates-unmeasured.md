# The effect of regraft attachment-arm estimates has not been measured

`fn midpoint()` splits the target branch in half and keeps the pruned subtree's old pendant length for approximate scoring ([packages/treetime/src/partition/marginal/sparse/walk.rs](../../packages/treetime/src/partition/marginal/sparse/walk.rs)). Only the shortlisted candidates receive arm optimisation; `RegraftSettings::optimize` defaults to 3 ([packages/treetime/src/optimize/params.rs](../../packages/treetime/src/optimize/params.rs)). Approximate lengths can therefore affect which placements receive arm optimisation.

[kb/proposals/regraft-search-schedule.md](../proposals/regraft-search-schedule.md#also-worth-fixing-cheaply) proposes estimating the split from removed differences `k` among an edge's `m` substitutions, at fraction `k/m` from the parent, and estimating the pendant from residual differences. `fn cross()` in [packages/treetime/src/partition/marginal/sparse/walk/parsimony.rs](../../packages/treetime/src/partition/marginal/sparse/walk/parsimony.rs) already updates the difference sets when the optional parsimony filter runs.

> [!IMPORTANT]
> **Investigation required.** Establish how often midpoint scoring excludes a placement that arm optimisation would prefer. The proposed formula is an unvalidated estimate. Check zero substitutions (`m = 0`), ambiguous states, gaps, unknowns and multiple partitions, and include the cost of obtaining counts when the parsimony filter is off.

> [!IMPORTANT]
> **Decision required.** Keep midpoint estimates, use validated parsimony-derived estimates, or optimise more candidates before selection. The choice can change the inferred topology and needs approval before implementation.

## Validation

On small trees, optimise every legal placement as a comparison and record which placements each shortlist retains. On larger inputs, compare final likelihood, selected moves and total time with fixed seeds and the same search limits.
