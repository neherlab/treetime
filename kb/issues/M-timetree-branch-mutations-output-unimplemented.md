# Timetree branch-mutation table output is unimplemented

In `packages/legacy/treetime/treetime/CLI_io.py#L144-L146` and `#L201-L203`, v0 writes `node`, `state1`, `pos`, `state2` in `find_clades()` order and then in mutation order. Positions are always one-based, even for zero-based tree annotations. Rows involving the ambiguous state are omitted unless `report_ambiguous` is set.

TreeTime v0 writes `branch_mutations.txt`, a tabular mapping of mutations to branches. V1 can emit mutation annotations in tree formats, but it does not write the separate table required by workflows that consume the v0 file contract.
