# No test compares the gain the regraft walk predicts with the gain a round realises

The tests of the regraft walk ([kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md)) compare each score with the likelihood of the recomputed regrafted tree on a seven-leaf tree. A bias that is the same at every place passes them. During the prototype, dropping the log 4 that each listed site without data adds to a combination biased the walk (a predicted gain of 86 log units in a round against about 18 realised) and passed every test ([kb/reports/2026-12-12-sparse-regraft-walk-prototype.md](../reports/2026-12-12-sparse-regraft-walk-prototype.md), section "Cost").

## Location

`fn regraft_scores()`: [`packages/treetime/src/partition/marginal/sparse/walk.rs`](../../packages/treetime/src/partition/marginal/sparse/walk.rs), and the rounds of the prototype, which live only in an untracked scratch test

> [!IMPORTANT]
> **Investigation required.** Add a test that runs one round (walk every eligible subtree, apply the best non-overlapping moves, rerun the marginal passes) on a dataset of a few hundred tips and asserts that the realised log-likelihood gain matches the sum of the predicted gains of independent moves within the fold accuracy.
