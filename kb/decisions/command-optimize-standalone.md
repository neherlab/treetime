# Standalone branch length optimization command

v1 exposes branch length optimization as a standalone CLI command `treetime optimize`. v0 performs branch length optimization only as an internal step within `optimize_tree()` during timetree inference, with no user-facing entry point.

## What v0 does

v0 optimizes branch lengths inside `TreeAnc.optimize_tree()` ([packages/legacy/treetime/treetime/treeanc.py#L1384-L1473](../../packages/legacy/treetime/treetime/treeanc.py#L1384-L1473)), which alternates between ancestral reconstruction and per-branch optimization. The default timetree command calls it. The `ancestral` command calls `infer_ancestral_sequences()` directly (`packages/legacy/treetime/treetime/wrappers.py#L619-L626`). The v0 CLI exposes `--max-iter` for timetree, but not a separate branch optimizer, convergence tolerance or damping factor.

The per-branch optimizer `GTR.optimal_t_compressed()` ([packages/legacy/treetime/treetime/gtr.py#L816-L920](../../packages/legacy/treetime/treetime/gtr.py#L816-L920)) uses Brent's method via `scipy.optimize.minimize_scalar`. The marginal outer loop applies exponential damping (factor 0.75) to branch length updates for stability.

There is no way for a v0 user to optimize branch lengths on a tree without also performing ancestral reconstruction or timetree inference.

## What v1 does

v1 adds a dedicated `treetime optimize` subcommand (`fn run_optimize()` in [packages/app-commands/src/commands/optimize/run.rs](../../packages/app-commands/src/commands/optimize/run.rs), core pipeline `fn run()` in [packages/treetime/src/optimize/pipeline.rs](../../packages/treetime/src/optimize/pipeline.rs)) that optimizes branch lengths given a tree and alignment. The command accepts user-facing parameters for convergence control.

### CLI arguments

| Argument                   | Default                                     | Purpose                                                    |
| -------------------------- | ------------------------------------------- | ---------------------------------------------------------- |
| `--tree`                   | Required unless `--build-tree` is set        | Input tree in Newick or Nexus                          |
| `--alignment`              | (required)                                  | FASTA alignment (supports compression)                     |
| `--model`                  | `infer`                                     | GTR model (JC69, K80, F81, HKY85, T92, TN93, JTT92, infer) |
| `--alphabet`               | `nuc`                                       | Nucleotide or amino acid alphabet                          |
| `--representation`         | `auto`                                      | Dense or sparse sequence representation                    |
| `--max-iter`               | 10                                          | Maximum outer iterations                                   |
| `--tolerance`              | 0.1                                         | Convergence tolerance (log-likelihood delta)               |
| `--output-all` (`-O`)      | (optional)                                  | Output directory for default outputs                       |
| `--output-node-data`       | `<dir>/optimize.node-data.json`             | Path for the augur-compatible node data JSON               |

### Algorithm

The command runs an iterative cycle of marginal ancestral reconstruction and per-branch optimization:

1. Read the alignments and read or build the tree. Create one partition per alignment by default or split it by its partition rules, sparse by default or dense with `--representation dense`.
2. Run Fitch reconstruction. Initialize marginal reconstruction (backward and forward passes).
3. Keep valid input branch lengths and fill the others with the observed substitution count divided by the effective sequence length, with fallbacks for indels and zero effective length (`--initial-branch-lengths`, `packages/treetime/src/optimize/dispatch.rs#L225-L252`).
4. Iterate until convergence or `max-iter`:
   - Run marginal reconstruction, computing total log-likelihood.
   - Stop on the convergence conditions of `run_optimize_loop()`.
   - Optimize free branch lengths with the method of `--optimizer`, by default Brent's method in $\sqrt{t}$ space as in v0. For edges in series, optimize one length while holding the others fixed, then redistribute the sum in the original proportions (equally for a zero initial sum). See [optimize-series-edges-joint-sum.md](optimize-series-edges-joint-sum.md). The Newton-Raphson method is documented separately in [optimize-newton-raphson-per-edge.md](optimize-newton-raphson-per-edge.md).
5. For one input tree and alignment, `--output-all` writes `optimize.nwk`, `optimize.nexus`, `optimize.model.json`, and `optimize.node-data.json` to the output directory.

### Augur node data JSON output

The command writes an augur-compatible node data JSON ([packages/app-output/src/augur_node_data_refine.rs](../../packages/app-output/src/augur_node_data_refine.rs)), consumed by `augur export v2 --node-data`. There is no augur "optimize" command, so the output contract is `augur refine` run WITHOUT `--timetree`: top-level `generated_by`, `alignment`, and `input_tree` for a supplied tree, plus per-node `branch_length`. Augur's non-timetree path sets `attributes = ['branch_length', 'confidence']` and skips the clock, date, and `num_date_confidence` fields ([augur/refine.py](https://github.com/nextstrain/augur/blob/024292af6daf/augur/refine.py)).

In non-timetree refine, augur reads `branch_length` from the unmodified input tree (it only instantiates `TreeAnc` to name internal nodes), whereas `optimize` writes the ML-optimized branch length into the same field. With `--build-tree`, the file includes `tree_build` instead of an input tree path. `augur export v2`'s `node_div()` consumes `branch_length` for cumulative divergence when `mutation_length` is absent.

The writer `fn write_augur_node_data_refine()` and its types (`AugurNodeDataJsonRefine` from the `util-augur-node-data-json` crate) are shared with the timetree command. The node data has no `confidence` field, because v1 writes no branch support ([kb/issues/M-io-branch-support-dropped-from-outputs.md](../issues/M-io-branch-support-dropped-from-outputs.md)). Both commands support `--divergence-units=mutations` to emit integer mutation counts instead of float subs/site values.

The per-branch optimization uses the GTR eigensystem decomposition to precompute branch-length-independent coefficients `k_c = (msg_child . V)_c * (msg_parent . V_inv^T)_c` for each alignment position. These coefficients allow computing log-likelihood, first derivative, and second derivative from the same cached exponentials. Dense partitions contribute per-position coefficients; sparse partitions group invariant positions by state pair with multiplicity counts (`fn get_coefficients()` [packages/treetime/src/partition/optimize/sparse.rs#L11-L27](../../packages/treetime/src/partition/optimize/sparse.rs#L11-L27)).

The same optimization machinery is reused by the timetree command to compute branch length likelihood distributions on a grid ([packages/treetime/src/timetree/inference/branch_length_likelihood.rs#L18-L81](../../packages/treetime/src/timetree/inference/branch_length_likelihood.rs#L18-L81)).

## Scientific background

### Maximum likelihood branch length estimation

Branch lengths in a phylogenetic tree represent expected substitutions per site along each edge. Given a fixed topology and a sequence alignment, maximum likelihood (ML) estimation finds the branch lengths that maximize the probability of observing the alignment data under a substitution model.

Felsenstein's pruning algorithm (Felsenstein, 1981) computes the likelihood of observing an alignment given a tree by recursing from leaves to root. At each internal node k with children i, j:

```
w_k(X) = [sum_Y P(X->Y, t_i) * w_i(Y)] * [sum_Z P(X->Z, t_j) * w_j(Z)]
```

where `P(X->Y, t)` is the transition probability from state X to Y over branch length t, computed from the substitution model rate matrix Q as `P(t) = exp(Qt)`.

The total log-likelihood is the sum over all alignment sites of the log of the root partial likelihood weighted by equilibrium frequencies.

### Eigendecomposition for efficient optimization

The GTR rate matrix Q can be decomposed as `Q = V * diag(lambda) * V^{-1}` where `lambda` are eigenvalues and V is the eigenvector matrix. This transforms the matrix exponential into:

```
P(t) = V * diag(exp(lambda_c * t)) * V^{-1}
```

V and V^{-1} are computed once per model. For each branch length t, only the diagonal `exp(lambda_c * t)` changes. The derivatives follow directly:

```
dP/dt  = V * diag(lambda_c * exp(lambda_c * t)) * V^{-1}
d^2P/dt^2 = V * diag(lambda_c^2 * exp(lambda_c * t)) * V^{-1}
```

This makes Newton-Raphson practical: likelihood, gradient, and curvature share the same exponential evaluations.

### Coordinate-wise optimization

Standard practice in phylogenetic ML software (RAxML, IQ-TREE, PhyML) is coordinate descent: optimize one branch length at a time, cycling through all branches, repeating until convergence. Clancy, Lyu, and Roch (arXiv 2507.22038) proved that for the two-state symmetric model on balanced binary trees, coordinate-wise ML converges exponentially fast to the MLE under standard regularity conditions. Each branch optimization is a one-dimensional problem with at most one stationary point under JC69 and F81 (Dinh and Matsen, arXiv 1507.03647).

## Why v1 adds this command

**Separation of concerns.** v0 bundles branch length optimization with ancestral reconstruction and timetree inference. Exposing optimization as a standalone command enables workflows where a user wants to refine branch lengths on an existing tree without a separate ancestral reconstruction or temporal inference command.

**Alignment quality assessment.** Comparing the log-likelihood before and after optimization reveals how well the substitution model fits the data. A large likelihood improvement indicates the input tree's branch lengths are inconsistent with the alignment under the chosen model.

**Pipeline composability.** The command reads standard tree and alignment files and writes annotated trees. It slots into pipelines where a tree from one tool (parsimony, neighbor-joining, external ML inference) needs branch length refinement under a specific substitution model before downstream analysis.

## Differences from v0's internal optimization

| Aspect              | v0 (internal)                            | v1 (standalone command)                                                                               |
| ------------------- | ---------------------------------------- | ----------------------------------------------------------------------------------------------------- |
| Exposure            | Internal method within `optimize_tree()` | Standalone CLI subcommand                                                                             |
| Convergence control | Internal marginal-loop settings                     | User-specified `--max-iter` and `--tolerance`                                                                |
| Outer loop damping  | Marginal loop: damping factor 0.75          | Exponential decay (`--damping`, default 0: no damping)                                                |
| Per-branch method   | Brent's method in sqrt(t) space          | `--optimizer`: Brent or Newton-Raphson in sqrt(t) space; default Brent |
| Partition support   | Dense only                               | Dense or sparse (`--representation`)                                                                           |
| Model selection     | `--gtr` (default `infer`)                  | User-specified via `--model`                                                                          |

The per-branch optimization method difference (Newton-Raphson vs Brent) is documented separately in [optimize-newton-raphson-per-edge.md](optimize-newton-raphson-per-edge.md).

## Practical impact

Users can run `treetime optimize --tree=tree.nwk --alignment=aln.fasta --output-all=out/` to refine branch lengths without running a separate ancestral reconstruction or timetree command. The default sparse run can collapse short internal branches, group siblings with shared mutations and hoist reversions. To retain the input topology, add `--no-collapse-short-branches --no-merge-shared-mutations --no-hoist-reversions`.

v1 offers the outer-loop exponential damping of v0 (`--damping`), but applies none by default, because optimizing edges in series as one sum removes the oscillation that damping suppressed in v0 ([optimize-damping-disabled-by-default.md](optimize-damping-disabled-by-default.md)).

## References

- Felsenstein, Joseph. 1981. "Evolutionary Trees from DNA Sequences: A Maximum Likelihood Approach." _Journal of Molecular Evolution_ 17(6):368-376. https://doi.org/10.1007/BF01734359
- Dinh, Vu, and Frederick A. Matsen IV. 2015. "The Shape of the One-Dimensional Phylogenetic Likelihood Function." arXiv:1507.03647. https://arxiv.org/abs/1507.03647
- Clancy, Killian M., Hanlin Lyu, and Sebastien Roch. 2025. "Sample Complexity of Branch-Length Estimation by Maximum Likelihood." arXiv:2507.22038. https://arxiv.org/abs/2507.22038
- Stamatakis, Alexandros. 2006. "RAxML-VI-HPC: Maximum Likelihood-Based Phylogenetic Analyses with Thousands of Taxa and Mixed Models." _Bioinformatics_ 22(21):2688-2690. https://doi.org/10.1093/bioinformatics/btl446
- Nguyen, Lam-Tung, Heiko A. Schmidt, Arndt von Haeseler, and Bui Quang Minh. 2015. "IQ-TREE: A Fast and Effective Stochastic Algorithm for Estimating Maximum-Likelihood Phylogenies." _Molecular Biology and Evolution_ 32(1):268-274. https://doi.org/10.1093/molbev/msu300
- Guindon, Stephane, and Olivier Gascuel. 2003. "A Simple, Fast, and Accurate Algorithm to Estimate Large Phylogenies by Maximum Likelihood." _Systematic Biology_ 52(5):696-704. https://doi.org/10.1080/10635150390235520
