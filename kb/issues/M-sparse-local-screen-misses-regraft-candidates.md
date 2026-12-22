# The local regraft screen can miss the best candidate

The test-only experimental [screen](../../packages/treetime/src/partition/marginal/sparse/walk/local.rs) estimates changes in log-likelihood without grouping missing sites. A wrong ranking can remove the best move before the full calculation. The CLI uses grouped scoring.

- **Synthetic check:** With 32 tips, 4,096 sites, short branches and shared missing runs, the grouped winner ranked first in 57 of 60 searches and in the top three in all 60 (ties within `1e-7`). Across 444 alternatives the median absolute gain error was 0.000348 and the maximum was 0.6934. Picking first lost up to 0.000107 in grouped log-likelihood. See `test_local_screen_short_branches_and_shared_missing_runs` in [local.rs](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_attach/tests/local.rs)
- **Larger trees:** On `sc2/5100`, the top three missed the grouped winner in 83 of 8,122 searches with alternatives. Taking the first choice lost up to 6.15 log units. Those measurements used a different sharing rule

> [!IMPORTANT]
> **Investigation required.** Trace the largest discrepancies to individual sites on the same pruned tree. Compare both scores with a fresh calculation and check whether the shortlist or drop rule excludes the best placement. Include overlapping missing runs, repeated changes, empty branches and wide nodes. Measure the full round, including rescoring and updates, before considering the screen for the CLI.
