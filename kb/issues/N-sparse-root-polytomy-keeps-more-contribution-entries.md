# A sparse star at the root keeps 79 entries instead of 71

The measured star had more grouped branch coefficients at the root than below it. Site counts and comparisons of the objective against dense passed.

> [!IMPORTANT]
> **Investigation required.** Repeat the ignored comparison and trace the first extra coefficient before attributing it to profile sharing. Only the below-root tree includes the additional tip `X` ([test_root_polytomy.rs#L126-L134](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_root_polytomy.rs#L126-L134)), so the comparison also changes the evidence outside the star.

## Contribution entries at the root

Release run, Thu 17 Dec 2026, [test_root_polytomy.rs](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_root_polytomy.rs):

- `short_branches`: 12 children, length 0.01, 60 sites, two `N` runs per tip except `c0`. Children `c1`, `c2`, `c3`, `c4`, `c6`, `c7`, `c8` and `c10` each add one entry at the root. The other four match
- `medium_star` and `large_star` passed. `test_root_polytomy_child_contributions_evaluate_the_sites_of_the_same_polytomy_below_the_root` remains ignored

The relative rule fixed a separate error below the root: a posterior above `1 - 1e-4` could hide a disagreeing child. The below-root cases of `test_root_polytomy_sparse_matches_dense` passed. Maximum branch-length difference against dense on `flu/h3n2/500` fell from 3.4e-4 to 2.4e-10. See [kb/decisions/sparse-fold-relative-tolerance.md](../decisions/sparse-fold-relative-tolerance.md).

## Production build

> [!IMPORTANT]
> **Investigation required.** Compare relative, absolute and bitwise sharing on the same mpox B.1 build (4,946 tips, 197,209 sites, 657 root children). Bitwise sharing doubled runtime, raised `log_lh_seq` by 26.6 nats and moved the root date by 2.54 days, beyond the absolute rule's 90% interval. Compare likelihood, dates and time. A separate `mpox/clade-ii/500` comparison timed `optimize` at 10.0 s (relative) and 15.7 s (absolute).

Exact alternative: [kb/proposals/sparse-shared-profiles-for-sites-without-data.md](../proposals/sparse-shared-profiles-for-sites-without-data.md).
