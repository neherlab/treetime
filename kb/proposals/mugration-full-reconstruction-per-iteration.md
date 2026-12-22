# Full forward-backward reconstruction per mugration GTR iteration

## Background

GTR parameter estimation from phylogenetic data follows the Expectation-Maximization (EM) framework (Dempster, Laird & Rubin, 1977). EM alternates between computing posterior state distributions given current parameters (E-step) and re-estimating parameters from those posteriors (M-step). For GTR on a tree, the E-step is Felsenstein's pruning algorithm (forward-backward message passing), and the M-step estimates substitution rates and equilibrium frequencies from expected transition counts (Holmes & Rubin, 2002).

Convergence guarantees require that the E-step uses messages computed under a single consistent model. Mixing messages from different models (stale forward + fresh backward) breaks the EM monotonicity property: log-likelihood is no longer guaranteed to increase each iteration.

## Current behavior

The iterative GTR refinement in `refine_gtr()` ([packages/treetime/src/gtr/refinement.rs](../../packages/treetime/src/gtr/refinement.rs)) follows v0: after the first fit, it runs one full marginal update under the fitted model, and every later fit counts with the forward-pass messages (`msg_to_child`) of that update. Each iteration updates backward messages via rate optimization but does not refresh forward messages, because v0's `infer_gtr(marginal=True)` ([packages/legacy/treetime/treetime/treeanc.py#L1544](../../packages/legacy/treetime/treetime/treeanc.py#L1544)) skips `_ml_anc_marginal()` when `sequence_reconstruction == 'marginal'`.

The mutation counting formula in `fn get_branch_mutation_matrix()` ([packages/treetime/src/gtr/infer_gtr/common.rs#L249-L254](../../packages/treetime/src/gtr/infer_gtr/common.rs#L249-L254)) computes the joint `P(child=i, parent=j | data)` from three components that may be under different GTR models:

- `msg_to_parent[i]`: subtree likelihood from backward pass with current GTR (fresh)
- `exp_qt[i,j]`: transition matrix from current GTR (fresh)
- `msg_to_child[j]`: outgroup likelihood from forward pass with the first fitted GTR (stale)

## Proposed change

Run a full marginal update under the current model before each count in the loop of `fn refine_gtr()`, in place of the single update after the first fit: call `partition.marginal_update(&gtr, graph, branch_lengths, cancel)?` at the start of every iteration and pass its forward messages, backward messages, and node states to `partition.count_transitions()`, which then drops the `rated` backward messages of the rate step as the only fresh part.

## Expected impact

- Both passes use the current model. This alone does not establish EM monotonicity for the rate and parameter updates.

> [!IMPORTANT]
> **Investigation required.** Compare iteration counts, fixed points, differences from v0 and the cost of the extra forward pass before changing the reference behavior.

## Validation plan

1. Compare v1 (current, stale forward) with v1 (proposed, fresh forward) on the mugration golden-master datasets
2. Check whether log-likelihood increases at each iteration
3. Measure how much results change beyond five iterations
4. Independent validation against BEAST or PhyML mugration output on a test dataset

## Related

- [kb/issues/M-mugration-refinement-counts-with-forward-messages-of-the-first-fit.md](../issues/M-mugration-refinement-counts-with-forward-messages-of-the-first-fit.md) - the open decision between the v0 order and this proposal

## References

- Dempster, A.P., Laird, N.M. & Rubin, D.B. (1977). Maximum likelihood from incomplete data via the EM algorithm. _J R Stat Soc B_, 39(1):1-38. [doi:10.1111/j.2517-6161.1977.tb01600.x](https://doi.org/10.1111/j.2517-6161.1977.tb01600.x)
- Holmes, I. & Rubin, G.M. (2002). An expectation maximization algorithm for training hidden substitution models. _J Mol Biol_, 317(5):753-764. [doi:10.1006/jmbi.2001.5391](https://doi.org/10.1006/jmbi.2001.5391)
- Felsenstein, J. (1981). Evolutionary trees from DNA sequences: a maximum likelihood approach. _J Mol Evol_, 17(6):368-376. [doi:10.1007/BF01734359](https://doi.org/10.1007/BF01734359)
