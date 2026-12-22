# The optimize loop often stops on a decreased likelihood with long branches

The optimize loop updates the branch lengths of all edges from the messages of the previous iteration, and can stop on a decrease from the best log-likelihood from the third evaluation on a fixed topology onward, after checking convergence and oscillation. It restores the best fit on that topology ([kb/decisions/optimize-damping-disabled-by-default.md](../decisions/optimize-damping-disabled-by-default.md)). On the example datasets every run stopped on convergence or after a single decline.

On simulated JC69 data with continuous gamma site rates (α = 0.5, 10000 sites) on the tree of `data/zika/86` with branch lengths times 10 (0.66 substitutions per site), optimize with `--model jc69` and without topology steps stopped on a decreased log-likelihood in 4 of 20 replicates, and 10 more stopped as oscillating. With the former `--gamma-categories 4` ([kb/decisions/remove-discrete-gamma-rate-variation.md](../decisions/remove-discrete-gamma-rate-variation.md)), 14 of 20 replicates stopped this way.

On the unscaled tree no replicate stopped this way. The returned branch lengths belong to the best iteration, but the loop may stop before it converges.

> [!IMPORTANT]
> **Investigation required.** Record the log-likelihood of each iteration of these runs and the size of the decrease. Check whether `--damping` removes the stops, and whether the decrease comes from the simultaneous update of all edges or from the sparse approximation (repeat in dense mode). The accuracy simulation in [kb/decisions/remove-discrete-gamma-rate-variation.md](../decisions/remove-discrete-gamma-rate-variation.md#why) uses these runs.

## Validation

- On the scaled tree, optimize stops on convergence in at least 19 of 20 replicates, or the decision on damping records why a stop on a decreased likelihood is the intended result
