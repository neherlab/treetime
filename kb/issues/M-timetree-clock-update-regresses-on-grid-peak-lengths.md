# In-loop clock update regresses on grid-peak branch lengths

Inside the refinement loop, `fn update_clock_model()` ([packages/treetime/src/timetree/round.rs#L258-L318](../../packages/treetime/src/timetree/round.rs#L258-L318)) re-estimates the clock model. The regression takes the length of each edge from `fn edge_length()` ([packages/treetime/src/clock/clock_regression.rs#L324-L335](../../packages/treetime/src/clock/clock_regression.rs#L324-L335)): `time_length * rate * gamma` when the edge has a time length, and the branch length of the round otherwise. Here `gamma` is the relaxed-clock rate multiplier of the edge.

`time_length` is the peak of the per-edge branch-length likelihood on its time grid of `GRID_POINTS` (300) points ([packages/treetime/src/timetree/inference/runner.rs#L37](../../packages/treetime/src/timetree/inference/runner.rs#L37), [packages/treetime/src/timetree/inference/runner.rs#L448](../../packages/treetime/src/timetree/inference/runner.rs#L448)). The grid converts branch length to time with the rate `clock_rate * gamma` ([packages/treetime/src/timetree/inference/runner.rs#L434-L446](../../packages/treetime/src/timetree/inference/runner.rs#L434-L446)), so the product `time_length * rate * gamma` gives back the branch length at the grid peak. The relaxed-clock factor cancels, and `--relax` does not scale the regression input.

The peak is not the ML branch length of the edge. The likelihood of an edge comes from the marginal update of the round, which propagates the profiles along the clock branch lengths of all edges (`fn RoundState::marginal_update()`, [packages/treetime/src/timetree/round.rs#L406-L410](../../packages/treetime/src/timetree/round.rs#L406-L410), which takes the clock length of an edge before its ML length in `fn timetree_branch_lengths()`, [packages/treetime/src/timetree/inference/runner.rs#L497-L514](../../packages/treetime/src/timetree/inference/runner.rs#L497-L514)). Each peak is therefore the most likely length of one edge while the other edges have the lengths that the current clock rate gives them, plus the quantization error of the grid. The regression input depends on the clock rate that the regression estimates, so the rounds form a loop.

v0 regresses on `mutation_length`, the ML branch length itself ([packages/legacy/treetime/treetime/clock_tree.py#L276](../../packages/legacy/treetime/treetime/clock_tree.py#L276)), which only the branch-length optimization sets ([packages/legacy/treetime/treetime/treeanc.py#L1225](../../packages/legacy/treetime/treetime/treeanc.py#L1225)). The two-length table of [kb/decisions/timetree-clock-constrained-profile-propagation.md](../decisions/timetree-clock-constrained-profile-propagation.md) assigns the root-to-tip regression to `RoundState::branch_lengths`, the v1 counterpart of `mutation_length`, but `fn edge_length()` uses those lengths only for edges without a time length.

## Measured effect

Release build of commit `d4d58665b` (`round.rs`, `clock_regression.rs` and `runner.rs` are unchanged since), `data/flu/h3n2/500/timetree-srd06.yaml`: two codon-position partitions with `gamma_categories: 4`, and the same configuration without gamma rate categories. Clock rate after each stage:

| Stage                                        | Without gamma rate categories | With gamma rate categories         |
| -------------------------------------------- | ----------------------------- | ---------------------------------- |
| Regression after the ML branch-length passes | 3.205e-3                      | 3.308e-3                           |
| Round 1                                      | 3.190e-3                      | 3.864e-3                           |
| Round 2 (last round of the default run)      | 3.183e-3                      | 4.420e-3                           |
| Rounds 3 to 6 (`--max-iter 6`)               | no change                     | 4.78e-3, 4.91e-3, 4.90e-3, 4.84e-3 |

- **Gamma rate categories make the loop grow**: without them, the rounds move the rate by less than 1 %. With them, the default run ends 39 % above the run without them, while the ML regression before the rounds differs by 3 %. The sequence log-likelihood falls from -13093 to -13272 while the rate rises, so the rounds move away from the ML fit
- **The partitions are not the cause**: one partition with gamma rate categories also rises (3.59e-3, 4.13e-3, 4.98e-3), and one partition without them ends at 3.18e-3
- **Regression input**: in the run with gamma rate categories, the root-to-tip divergences of the regression (`timetree.rtt.tsv`) are a median 1.38 times the ML divergences; without them the factor is 1.04
- **Probe with the ML lengths**: with `fn edge_length()` returning the branch length of the round on every edge, the rate stays at 3.308e-3 for 6 rounds with gamma rate categories and at 3.205e-3 without them
- **v0**: the ML tree length stays constant through the rounds, and on `data/flu/h3n2/500` the rate stays between 3.11e-3 and 3.18e-3

A likely reason for the growth, not tested on its own: with gamma rate categories, the posterior weight of each category at a site depends on the lengths of the other edges, so longer clock lengths give longer peaks, which give a higher rate.

> [!IMPORTANT]
> **Investigation required.** The effect is measured on `data/flu/h3n2/500` only. Measure the clock rate after each round and the node dates on `data/ebola/{20,100,362}` and `data/flu/h3n2/{20,200}`, with and without `--gamma-categories 4`, once as is and once with the ML lengths in the regression.

## Fix direction

Build the edge lengths of the regression in `fn update_clock_model()` from `RoundState::branch_lengths`, the ML lengths of the round, as v0 and the profile-propagation decision do. The probe above shows the effect of this change on the SRD06 example.

## Impact

- With `--gamma-categories`, the clock rate drifts upward through the dating rounds and moves every node date: +39 % on the SRD06 example
- Grid quantization adds noise to the root-to-tip divergences that the clock rate is fitted from
- The regression input differs from the v0 input on every edge with a time length
