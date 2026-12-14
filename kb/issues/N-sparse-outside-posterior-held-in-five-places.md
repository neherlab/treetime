# Sparse outside posterior at sites without data is held in five places

At a site where a node's subtree has no data, the sparse passes hold the node's posterior in `GloballyMissing`, in explicit carried sites (`child_missing`), in outside groups (`SparseNodeState.outside`), in the per-site fill of `outside_message()` of the regraft walk, and in a direct read of the parent posterior in the transition counts. `msg_to_child` leaves these sites out, so each reader rebuilds the outside posterior in its own way, leaves and internal nodes store the carried sites in different fields, and the forward pass splits the no-data range in three to choose among them.

The fill of `outside_message()` makes one single-site entry per site without data below the evaluated edge, the cost that partial groups removed from the passes ([kb/reports/2026-12-13-sparse-partial-groups-missing-data.md](../reports/2026-12-13-sparse-partial-groups-missing-data.md)); it was not measured on alignments with long `N` runs.

Proposed fix: [kb/proposals/sparse-missing-data-one-outside-carry.md](../proposals/sparse-missing-data-one-outside-carry.md). The state key at sites without data, at leaves and at the root, has to be settled first.

**Acceptance:** one representation of the outside posterior at sites without data; the sparse-against-dense tests of `test_missing_data.rs`, `test_globally_missing.rs` and `test_root_polytomy.rs` pass at their tolerances; `test_attach.rs` passes without the per-site fill.
