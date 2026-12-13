# Regraft scoring rebuilds the list of explicit sites for each placement

In [attach.rs](../../packages/treetime/src/partition/marginal/sparse/attach.rs), both insertion scoring and message combination construct a `KeyedLayout`. Each call to `keyed_sites` collects variable positions and reference changes, unions their single-site intervals, queries the frame and fills in the reference for each message. Adjacent placements can repeat much of this work.

[ProfilePath](../../packages/treetime/src/partition/marginal/sparse/path_states.rs) prepares inherited references once per round. Gaps and unknown runs with no residue evidence contribute through ranges. The [December 14 counts](../reports/2026-12-14-regraft-walk-on-collected-events.md) included individual missing positions that this code no longer enumerates.

> [!IMPORTANT]
> **Investigation required.** Measure the share of proposal time and allocations in `keyed_sites` with the current [walk](../algo/sparse-regraft-walk.md). Count how many candidates two successive layouts share. If reuse looks worthwhile, compare a merge of sorted positions with the current union. Include the cost of retaining extra lists on deep paths.

Check unfiltered placement scores, screened targets and selected moves. Include a reference change inside one arm's no-data range where another arm has evidence.
