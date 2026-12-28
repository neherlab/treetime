# The clock regression loses digits on sampling dates that lie close together

`struct ClockSet` [packages/treetime/src/clock/clock_set.rs#L9-L16](../../packages/treetime/src/clock/clock_set.rs#L9-L16) holds raw sums over the tips of the fit: $n$, $\sum t$, $\sum t^2$, $\sum d$, $\sum d^2$ and $\sum td$, with calendar dates $t$ and root-to-tip divergences $d$. The rate, the chi-square and the correlation come from differences of these sums, such as the determinant $n \sum t^2 - (\sum t)^2$ of `fn determinant()` [packages/treetime/src/clock/clock_set.rs#L60-L62](../../packages/treetime/src/clock/clock_set.rs#L60-L62). For dates near the year 2000 that span only days, each such difference cancels about $2 \log_{10}(\bar t / \sigma_t)$ of the 16 significant digits of an `f64`, where $\bar t$ is the mean date and $\sigma_t$ the spread of the dates. v0 uses the same raw sums (`base_regression()` [packages/legacy/treetime/treetime/treeregression.py#L7](../../packages/legacy/treetime/treetime/treeregression.py#L7)).

## Evidence

- Five points dated 2020.250 to 2020.254: the raw-sum fit misses the rate by 1.3e-4 relative, gives a negative chi-square, and gives a correlation above 1 (measurement of the clock numerics audit)

## Held fix

Commit `0d50956` on branch `triage/fix/numerics-audit-findings` keeps the count, the means and the centered moments of each set, and merges and removes sets with the pairwise update of Chan, Golub and LeVeque (1979, "Updating formulae and a pairwise algorithm for computing sample variances", STAN-CS-79-773). The owner held it on Mon 28 Dec 2026, because:

- It moves dates of the reference runs by up to 5 days
- It removes one group of two samples from the tree of the Ebola 362 skyline run, and the cause is unknown
- Its root search still finds the set outside a subtree by removing the subtree from the rounded total, as `fn forward_node()` does today (`clock_to_child = parent - clock_from_child`, [packages/treetime/src/clock/clock_regression.rs#L251](../../packages/treetime/src/clock/clock_regression.rs#L251)), and this subtraction can erase a small difference

## Conditions for a reworked fix

- Explain why the group of two samples leaves the Ebola 362 skyline tree
- Combine the groups outside a subtree directly, from the sets of the sibling subtrees and the set outside the parent, without a subtraction
- Compare the outputs with `rust` (`just smoke`) and explain each date that moves
- Record the difference from v0, which comes from round-off only, in [kb/decisions/clock-ordinary-least-squares-regression.md](../decisions/clock-ordinary-least-squares-regression.md) with the user's approval

> [!IMPORTANT]
> **Investigation required.** The cause of the lost group in the Ebola 362 skyline tree is unknown. Run the skyline case with the raw-sum fit and with the centered fit, find the first step where the two trees differ, and check whether the difference comes from the fit itself or from a root position or outlier flag that changes with it.
