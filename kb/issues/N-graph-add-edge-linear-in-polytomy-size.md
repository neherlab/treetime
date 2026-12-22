# `Graph.add_edge()` is linear in the number of children of the source

`fn Graph.add_edge()` checks every outbound edge of the source node for an existing edge to the same target before it adds the edge. `fn Graph.reparent_edge()` makes the same check on the new source.

## Location

- `fn Graph.add_edge()` [`packages/treetime-graph/src/graph_ops.rs#L40-L71`](../../packages/treetime-graph/src/graph_ops.rs#L40-L71)
- `fn Graph.reparent_edge()` [`packages/treetime-graph/src/graph_ops.rs#L73-L114`](../../packages/treetime-graph/src/graph_ops.rs#L73-L114)

## Impact

Adding $k$ children to one node costs $O(k^2)$. Trees built from low-divergence data have polytomies with hundreds to thousands of children, and the tree builder attaches samples and moves subtrees there repeatedly.

## Fix

Check the inbound edges of the target instead: in a tree the target has at most one parent, so the check becomes constant-time.
