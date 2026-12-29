# Support unary parents in SPR search

At `3e03a8b68`, the [six-tip example](../reports/2026-12-29-spr-review.md#six-tip-reproduction) with a unary node succeeds under ordinary optimize and exits 1 with `--spr`. The message is “Node 1 has no other child than the pruned subtree. This is an internal error.” A legal input topology blocks the whole search.

In `packages/treetime/src/partition/marginal/sparse/`, `rounds.rs::candidates` visits every edge. A subtree with no sibling can receive a winning score. When the batch checks it, `regraft.rs::site` requires at least one other child. The existing binary case suppresses a parent with one child **after** pruning. Here the parent already has one child **before** pruning and would become an empty tip.

Exclude those prune edges before ranking unless the editor can safely remove the resulting chain. Keep their descendants eligible and preserve named unary nodes and their observations. Keep a defensive check in the editor. Check for the same condition at a unary root.

Add the reproducer to the optimizer tests, include a chain of two unary nodes, and verify that other improving moves still run. Compare tip IDs, reconstructed observations and post-move likelihood against a fresh reconstruction. Exercise both a root and an internal unary node.
