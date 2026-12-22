# Regraft scoring rebuilds the list of explicit sites for each placement

In [attach.rs](../../packages/treetime/src/partition/marginal/sparse/attach.rs), both insertion scoring and message combination construct a `KeyedLayout`. Each call to `keyed_sites` collects variable positions and reference changes, unions their single-site intervals, queries the frame and fills in the reference for each message. Adjacent placements can repeat much of this work.

[ProfilePath](../../packages/treetime/src/partition/marginal/sparse/path_states.rs) prepares inherited references once per round. Gaps and unknown runs with no residue evidence contribute through ranges. In a single-threaded radius-2 round on `sc2/2844`, skipping key entries where the message had no data reduced the mean listed sites per combination from 1,680 to 286 over 55,313 combinations. The same 226 moves were selected. The 61 s spent gathering sites in the 174 s baseline included those missing positions.

> [!IMPORTANT]
> **Investigation required.** Measure the share of proposal time and allocations in `keyed_sites` with the current [kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md). Count how many candidates two successive layouts share. If reuse looks worthwhile, compare a merge of sorted positions with the current union. Include the cost of retaining extra lists on deep paths.

Check unfiltered placement scores, screened targets and selected moves. Include a reference change inside one arm's no-data range where another arm has evidence.
