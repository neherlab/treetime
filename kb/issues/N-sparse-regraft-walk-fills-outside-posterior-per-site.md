# Sparse outside posterior at sites without data: the regraft walk fills it per site

`msg_to_child` leaves out the sites where the child's subtree has no data. The regraft walk needs the outside posterior there, so `fn outside_message()` ([`packages/treetime/src/partition/marginal/sparse/attach.rs`](../../packages/treetime/src/partition/marginal/sparse/attach.rs)) fills it in from the parent's posterior, one listed entry per site.

The fill of `outside_message()` makes one single-site entry per site without data below the evaluated edge, the cost that partial groups removed from the passes ([kb/reports/2026-12-13-sparse-partial-groups-missing-data.md](../reports/2026-12-13-sparse-partial-groups-missing-data.md)); it was not measured on alignments with long `N` runs.

The passes hold the outside posterior in one place since 2026-12-14, `SparseNodeState.outside` (`struct Outside`), as groups keyed by the inherited Fitch state; the walk does not use it.

Proposed fix: [kb/proposals/sparse-missing-data-one-outside-carry.md](../proposals/sparse-missing-data-one-outside-carry.md), "Open: the outside message covers every site".

**Acceptance:** `outside_message()` without the per-site fill; the sparse-against-dense tests of `test_missing_data.rs`, `test_globally_missing.rs` and `test_root_polytomy.rs` pass at their tolerances; `test_attach.rs` passes without the per-site fill.
