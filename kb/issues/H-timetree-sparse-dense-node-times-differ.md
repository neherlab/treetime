# Sparse and dense marginal timetree runs give different node times

The marginal time inference gives different node times in dense and in sparse mode for the same tree, alignment, clock rate, and indel policy. With JC69 and no per-site rates, the two modes compute the same branch-length likelihood and should give the same node times. The main cause is the forward fold of non-root posteriors ([M-sparse-non-root-posterior-folds-sites-where-a-child-disagrees.md](M-sparse-non-root-posterior-folds-sites-where-a-child-disagrees.md)); two smaller residuals remain without a known cause.

`test_gm_runner_marginal_sparse_dense_consistency` [`packages/treetime/src/timetree/inference/__tests__/test_gm_runner/test_gm_runner_marginal_sparse.rs#L9-L25`](../../packages/treetime/src/timetree/inference/__tests__/test_gm_runner/test_gm_runner_marginal_sparse.rs#L9-L25) runs v1 dense and v1 sparse on the same inputs and compares their node times. It holds only the `flu_h3n2_20` case, at `epsilon = 1e-2`.

## Severity

Sparse is the default representation, because `fn infer_dense()` always returns `false` [packages/treetime/src/partition/algo/infer_dense.rs#L1-L7](../../packages/treetime/src/partition/algo/infer_dense.rs#L1-L7). Every default `timetree` run with an alignment therefore reports dates that differ from the dense result, which the project rules name as an independent oracle for sparse mode.

## Cause

The sparse forward pass replaces the posterior of a non-root node by the shared profile of its state when the posterior exceeds $1 - 10^{-4}$ and the labels of its two messages agree, also when a child carries a substitution or has no data at the site ([packages/treetime/src/partition/marginal/sparse/message.rs#L104-L105](../../packages/treetime/src/partition/marginal/sparse/message.rs#L104-L105), called from [packages/treetime/src/partition/marginal/sparse/forward.rs#L180-L188](../../packages/treetime/src/partition/marginal/sparse/forward.rs#L180-L188)). `fn compute_msg_to_child()` then divides the folded profile, instead of the posterior, by the message of each child ([packages/treetime/src/partition/marginal/sparse/forward.rs#L271-L280](../../packages/treetime/src/partition/marginal/sparse/forward.rs#L271-L280)). The outside messages of the children and the branch-length contributions built from them change, and with them the branch-length distributions that the time inference reads. Only edges whose parent is not the root change, which matches the per-edge evidence below, where the root edges agree.

## Evidence

### Forward fold switched off

Largest node-time difference between the modes, in years, before and after an experiment that changes only the `fold_eps` of the forward call of `fn combine_messages()` from `POSTERIOR_FOLD_EPS` to -1, so that the forward pass never folds by the threshold. The backward fold stays at 1e-15, and the root sequence log-likelihood of each representation stays unchanged. Setup: the `test_gm_runner` support function `fn marginal_node_times()` with the inputs of the fixtures (the v0-rerooted tree and clock rate), JC69, no coalescent prior, one marginal update at the input lengths, without the ML branch-length pre-step; commit `1ae952278`, one measurement per case, not repeated. "Node time" is the time the test compares; "median" is the largest difference of the posterior medians. "Both" means that the two indel policies gave the same values.

| Input         | Indels  | Node time, fold | Node time, no fold | Median, fold | Median, no fold |
| ------------- | ------- | --------------: | -----------------: | -----------: | --------------: |
| `tiny`        | Both    |          0.8562 |            2.3e-13 |        1.019 |         2.3e-13 |
| `short`       | Both    |          0.3290 |            2.3e-13 |     0.005092 |         2.3e-13 |
| `fixed`       | Both    |               0 |                  0 |            0 |               0 |
| `missing`     | Both    |         0.01653 |             0.1142 |      0.02192 |          0.1142 |
| `poly`        | Both    |          3.2e-4 |                  0 |       3.3e-4 |               0 |
| `flu_h3n2_20` | Both    |        0.001687 |            2.3e-13 |       4.8e-4 |         4.5e-13 |
| `ebola_20`    | Include |          9.7e-4 |            9.1e-11 |       1.9e-5 |         3.8e-10 |
| `ebola_20`    | Exclude |          5.1e-4 |            3.3e-11 |       2.3e-5 |         8.9e-11 |
| `tb_20`       | Both    |          0.2115 |            5.7e-12 |       0.2641 |         5.9e-12 |
| `dengue_20`   | Include |         0.02380 |            4.8e-10 |     0.004016 |          6.6e-7 |
| `dengue_20`   | Exclude |         0.02011 |            6.8e-10 |      0.01231 |          7.7e-9 |
| `rsv_a_20`    | Include |        0.007338 |            9.2e-11 |       9.4e-4 |         2.6e-10 |
| `rsv_a_20`    | Exclude |        0.008426 |            2.0e-10 |       9.6e-4 |         2.1e-10 |
| `lassa_L_20`  | Include |         0.02417 |             1.5e-5 |     0.009647 |          1.5e-5 |
| `lassa_L_20`  | Exclude |        0.005922 |             7.3e-6 |     0.008464 |          1.3e-5 |
| `zika_20`     | Both    |        0.002636 |            4.1e-12 |       7.3e-5 |         3.9e-12 |

Inputs that are not fixtures, one site each unless stated, JC69, clock rate 0.01:

- `tiny`: `((A:0.001,B:0.1)P:0.001,C:0.001)R;`, bases `A`, `C`, `A`, dates 2001, 2010, 2000. One substitution on the edge to `B` is enough for the difference. The single site tests agreement between the representations, not the accuracy of a date from one observation
- `short`: `tiny` with nine invariant sites added; the largest difference is at the non-root node `P`
- `fixed` and `missing`: `tiny` with the base of `B` replaced by `A` and by `N`
- `poly`: the four-tip binary tree and 40-site alignment of the per-edge table below

On `flu_h3n2_20`, the largest difference with the fold, 0.0017 years at `NODE_0000015`, lies within the 0.01-year tolerance of the test.

### Residuals

- **`missing`**: with the fold off, the difference grows from 0.0165 to 0.114 years. The per-edge objectives of the two modes agree within 3e-16 nats at the three sampled branch lengths, which do not establish equality over the whole grid
- **`lassa_L_20`**: with the fold off, `NODE_0000004` still differs by 1.5e-5 years (indels included) and 7.3e-6 years (indels excluded)

> [!IMPORTANT]
> **Investigation required.** Find the cause of the two residuals: compare the dense and sparse branch-length distributions of the edges above the differing nodes of `missing` and `lassa_L_20` over the whole grid, with the forward fold off.

### Per-edge log-likelihoods

Per-edge log-likelihoods of the two partitions, JC69, one `marginal_update` at the tree's branch lengths, on the 4-sequence, 40-site alignment `POLYTOMY_ALIGNMENT` of `packages/treetime/src/partition/__tests__/test_set.rs`: the whole-tree log-likelihoods agree within $10^{-12}$, but the per-edge log-likelihoods (`evaluate_with_indels_log_lh_only` at the branch lengths 0.001, 0.01 and 0.1) do not. Sparse minus dense:

| Tree                                                | Edge   | 0.001                | 0.01                 | 0.1                  |
| --------------------------------------------------- | ------ | -------------------- | -------------------- | -------------------- |
| `(((A:0.01,B:0.02)N:0.005,C:0.015)P:0.01,D:0.03)R;` | N to A | 0.03127              | 0.03117              | 0.03013              |
| same                                                | N to B | 0.01092              | 0.01148              | 0.01118              |
| same                                                | P to N | $1.30 \cdot 10^{-4}$ | $1.29 \cdot 10^{-4}$ | $1.23 \cdot 10^{-4}$ |
| same                                                | P to C | 0.00681              | 0.00679              | 0.00658              |
| `((A:0.01,B:0.02,C:0.015)P:0.01,D:0.03)R;`          | P to A | 0.03081              | 0.03071              | 0.02975              |
| same                                                | P to B | 0.00963              | 0.01021              | 0.00995              |
| same                                                | P to C | 0.00759              | 0.00838              | 0.00820              |

The edges from the root (R to P, R to D) agree within $10^{-14}$. The difference changes with the branch length by up to $10^{-3}$ nats, so it changes the shape of the branch-length likelihood, not only its level. In one probe run at commit `1ae952278`, not repeated, the N-to-A row of the binary tree gives the same values (+0.0312722, +0.0311712, +0.0301318 nats), and with the forward fold off all three differences fall below 9e-14 nats. On `dengue_20`, edge `NODE_0000003` to `OR235937`, sparse minus dense is +0.907, +0.939, and +0.912 nats at the same lengths, and below 3e-10 nats with the fold off. On `tiny`, a change of the length of the edge `P` to `A` from 0.001 to 0.1 changes the full-tree log-likelihood by -0.096590925 nats in both modes; the dense edge objective changes by the same amount, the sparse one by -0.097294464, and the sparse one without the forward fold by -0.096590925.

### Grid argmax and median

The node time is the grid point with the largest posterior density (`fn likely_time()` [packages/treetime-distribution/src/distribution_core/function.rs#L212-L220](../../packages/treetime-distribution/src/distribution_core/function.rs#L212-L220)); for an internal root, the forward pass uses the median instead [packages/treetime/src/timetree/inference/forward_pass.rs#L195-L206](../../packages/treetime/src/timetree/inference/forward_pass.rs#L195-L206). The two modes have slightly different branch-length optima, so their posterior grids differ in start and spacing, and a small continuous difference can move the grid argmax by one grid cell. On `flu_h3n2_20` at `df43a205d`, the posterior of `NODE_0000011` had 631 points with spacing $6.350 \cdot 10^{-3}$ in dense mode and 629 points with spacing $6.366 \cdot 10^{-3}$ in sparse mode. Its peaks, from a parabola through the three largest grid values, lay at 2006.70080 and 2006.70092, $1.2 \cdot 10^{-4}$ apart, and its medians $4 \cdot 10^{-5}$ apart, but the grid argmaxes were 2006.70233 and 2006.69825, $4.1 \cdot 10^{-3}$ apart.

### Measurements before the missing-data fix

Before commits `e380322ea`, `a084a38c8`, and `ef5cc6a21`, which leave sites where a child subtree has no data out of the sparse messages and the branch-length objective, the differences were larger. Largest node-time difference in years, same fixture inputs, JC69, no coalescent prior, at `df43a205d` (trapezoid rule in the convolutions; in parentheses at `f4bd506d0`, rectangle sums, where it differs):

| Dataset       | Node time, include indels | Node time, exclude indels | Node                            | Median, include indels | Median, exclude indels |
| ------------- | ------------------------- | ------------------------- | ------------------------------- | ---------------------- | ---------------------- |
| `flu_h3n2_20` | 4.1e-3 (7.3e-4)           | 4.1e-3 (7.3e-4)           | `NODE_0000011` (`NODE_0000015`) | 7.4e-4 (4.2e-4)        | 7.4e-4 (4.2e-4)        |
| `ebola_20`    | 0.070 (0.071)             | 0.099 (0.096)             | `NODE_0000014`                  | 0.069                  | 0.097 (0.098)          |
| `tb_20`       | 0.237 (0.238)             | 0.237 (0.238)             | `NODE_0000007`                  | 0.235 (0.262)          | 0.235 (0.262)          |
| `dengue_20`   | 0.605 (0.576)             | 0.626 (0.627)             | `NODE_0000001`                  | 0.575                  | 0.582                  |
| `rsv_a_20`    | 0.681 (0.692)             | 0.721 (0.713)             | `NODE_0000009`                  | 0.688                  | 0.698                  |
| `lassa_L_20`  | 0.975 (0.931)             | 1.167 (1.106)             | `NODE_0000005`                  | 1.046 (0.971)          | 0.995 (0.964)          |

- `mpox_clade_ii_20` exceeded the 300 s test timeout for the dense and the sparse run together
- `zika_20` differed by $1.8 \cdot 10^{-3}$ years at `NODE_0000014` with indels included and excluded
- At `3825359a2`, `timetree` on `data/ebola/20` with `--clock-rate=0.001 --keep-root --model=jc69 --seed=1` gave node dates that differed by up to 0.0495 years (at `NODE_0000013`) between `--representation dense` and `--representation sparse`. That run includes the ML branch-length pre-step

At those commits, the time passes read the two modes only through their branch-length distributions: on every dataset of the table, both indel policies, and both code states, the sparse setup run with the dense branch-length distributions gave the dense node times exactly, and the dense setup run with the sparse distributions gave the sparse node times exactly. The trapezoid rule changed how strongly the per-edge difference showed: on `flu_h3n2_20` the largest median difference grew from $4.2 \cdot 10^{-4}$ (`f4bd506d0`) to $7.4 \cdot 10^{-4}$ years (`df43a205d`), and on the other five datasets the median differences changed by at most 11%, in both directions. At `df43a205d`, the edge to the tip `A/New_Hampshire/12/2012` alone moved the grid argmax of `NODE_0000011` by $4.2 \cdot 10^{-3}$ years but its parabolic peak by $7.6 \cdot 10^{-5}$ and its median by $9 \cdot 10^{-6}$; on the four edges whose replacement moved that grid argmax most, the two modes differed most at branch length 0, the hard end of the grid (peak-normalized negative log-likelihood differences of $2.8 \cdot 10^{-4}$ to 0.12 at length 0, below $3 \cdot 10^{-6}$ at the peak). On `dengue_20`, all 38 branch-length distributions of the two modes had the same grid (300 points, same start and spacing) but different values: the peak moved by one grid cell on some edges (edge 0: 21.07 years dense, 20.68 years sparse), and the peak-normalized negative log-likelihood at the grid middle differed by about 3% (edge 0: 104.2 dense, 107.2 sparse).

## Fix direction

Fix the forward fold ([M-sparse-non-root-posterior-folds-sites-where-a-child-disagrees.md](M-sparse-non-root-posterior-folds-sites-where-a-child-disagrees.md)), then find the cause of the two residuals. Validation: the node times of the table above agree between the modes, and `test_gm_runner_marginal_sparse_dense_consistency` holds the other fixture datasets.

## Related issues

The sparse backend is the default of every run ([N-representation-infer-dense-stub.md](N-representation-infer-dense-stub.md)), and the dense backend is its independent oracle.

- [M-sparse-non-root-posterior-folds-sites-where-a-child-disagrees.md](M-sparse-non-root-posterior-folds-sites-where-a-child-disagrees.md): the forward fold that causes the main part of this issue
- [H-ancestral-sparse-dense-internal-residues-diverge.md](H-ancestral-sparse-dense-internal-residues-diverge.md): the same fold changes the reconstructed internal residues
