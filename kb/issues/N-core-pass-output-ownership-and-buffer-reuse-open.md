# Pass output ownership and buffer reuse remain open

`optimize_edge_lengths` in `packages/treetime/src/optimize/dispatch.rs` updates a borrowed edge map and returns the unconverged edges. The scans in `packages/treetime-graph/src/schedule_scan.rs` return typed outputs.

> [!IMPORTANT]
> **Decision required.** Which stages should return distinct output types, and can numerical callbacks share more than the schedule? Node and directed-edge indexing support different message layouts. Reusing buffers after topology changes requires invalidation; fresh buffers cost allocations. Compare these costs before choosing a layout ([kb/proposals/graph-pure-transform-architecture.md](../proposals/graph-pure-transform-architecture.md)).
