# Sparse root polytomy keeps more contribution entries than the same star below the root

The sparse forward pass folded a posterior below the root once it exceeded $1 - 10^{-4}$, also where a child disagrees with the node, so the outside messages of the children and their branch-length objectives lost the difference. The relative fold of [kb/decisions/sparse-fold-relative-tolerance.md](../decisions/sparse-fold-relative-tolerance.md) applies one rule at the root and below it and removes that defect: the below-root cases of `test_root_polytomy_sparse_matches_dense` ([`packages/treetime/src/partition/marginal/sparse/__tests__/test_root_polytomy.rs`](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_root_polytomy.rs)) pass, and on `flu/h3n2/500` the `optimize` branch lengths of sparse and dense differ by at most 2.4e-10, against 3.4e-4 with the threshold fold.

Two items remain.

## Contribution entries at the root

`test_root_polytomy_child_contributions_evaluate_the_sites_of_the_same_polytomy_below_the_root`, case `short_branches` (12 children, branch length 0.01, 60 sites, 2 `N` runs in every tip but `c0`), stays ignored. A release rerun on 2026-12-17 counted 79 grouped coefficient entries at the root and 71 below it. Children `c1`, `c2`, `c3`, `c4`, `c6`, `c7`, `c8` and `c10` each have one extra entry. The other four agree. The `medium_star` and `large_star` cases pass.

The test compares the lengths of the grouped contribution lists. The separate site-count and dense objective checks pass. Trace the first extra coefficient before attributing the difference to folding or estimating its cost on larger trees.

## Production build

> [!IMPORTANT]
> **Investigation required.** The threshold fold moved `log_lh_seq` of a production mpox B.1 build (4,946 tips, 197,209 sites, root polytomy of 657 children) by 26.6 nats against the exact bitwise rule, and its root date by 2.54 days, out of its 90% interval; the exact rule doubled the run time. Run the same build with the relative fold and compare the log-likelihoods, the node dates, and the run time with both earlier runs. On `mpox/clade-ii/500`, the relative fold runs `optimize` in 10.0 s against 15.7 s with the threshold fold.

## Related

- [kb/proposals/sparse-shared-profiles-for-sites-without-data.md](../proposals/sparse-shared-profiles-for-sites-without-data.md): class-keyed shared profiles, exact without a tolerance
