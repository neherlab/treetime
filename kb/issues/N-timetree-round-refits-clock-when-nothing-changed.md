# Timetree rounds refit the clock model when nothing changed

`fn refinement_round()` calls `fn update_clock_model()` unconditionally [packages/treetime/src/timetree/round.rs#L68](../../packages/treetime/src/timetree/round.rs#L68) [packages/treetime/src/timetree/round.rs#L265](../../packages/treetime/src/timetree/round.rs#L265), also when no sequence changed and no polytomy was resolved. The regression excludes clock-filter outliers but can include inferred dates of undated tips. With an estimated rate and a coalescent prior, the update also steps the rate and updates its probe window before regression (`packages/treetime/src/timetree/round.rs#L271-L292`). Unchanged node times do not imply an unchanged rate or window.

> [!IMPORTANT]
> **Investigation required.** Measure the cost of repeated fits with identical inputs and check for any change in convergence.

> [!IMPORTANT]
> **Decision required.** The unconditional refit follows the schedule of v0, which refits the clock model in every `make_time_tree()` call through `init_date_constraints()` [packages/legacy/treetime/treetime/clock_tree.py#L418](../../packages/legacy/treetime/treetime/clock_tree.py#L418) [packages/legacy/treetime/treetime/clock_tree.py#L374](../../packages/legacy/treetime/treetime/clock_tree.py#L374), and `TreeTime.run()` calls `make_time_tree()` in every iteration [packages/legacy/treetime/treetime/treetime.py#L342-L349](../../packages/legacy/treetime/treetime/treetime.py#L342-L349). The options are:
>
> - Keep v0 parity and close this issue
> - Skip the refit when all regression inputs are unchanged, and record the divergence from v0 in `kb/decisions/`

## Proposed implementation plan

The cited locations are current: `fn refinement_round()` [packages/treetime/src/timetree/round.rs#L39](../../packages/treetime/src/timetree/round.rs#L39) builds `RoundOutcome` and then calls `fn update_clock_model()` at line 68 without a condition.

- **Keep v0 parity**: delete this issue; no code change
- **Skip the refit when nothing changed**:
  1. Measure first: count the rounds in which `RoundOutcome` reports zero `sequence_changes`, an unchanged `topology`, and a `time_change` of zero on the `data/` datasets, and the time of `fn update_clock_model()` in those rounds. Stop and keep parity when the cost is negligible
  2. Preserve the marginal rate step and its window update. Reuse the previous regression only when topology, branch lengths, regression dates, outliers and the rate argument match the previous fit
  3. Test in `packages/treetime/src/timetree/__tests__/`: a round with unchanged regression inputs returns the clock model unchanged, compared as a whole value with the clock model of the input state
  4. With approval, record the divergence from v0 in `kb/decisions/`, and check for byte-identical outputs with `just smoke`
