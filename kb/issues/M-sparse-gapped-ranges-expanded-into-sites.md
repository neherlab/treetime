# Gapped ranges with data below are expanded into explicit sites

[candidate_sites](../../packages/treetime/src/partition/marginal/sparse/vertex.rs) takes the node's `non_char` ranges outside its missing ranges and inserts every position of them as a candidate site:

```rust
let gapped = range_difference(&obs.ranges.non_char, no_data);
for pos in gapped.iter().flat_map(|&(start, end)| start..end) {
```

These are positions where the node's Fitch state is a gap but a descendant has data, such as sequence gained by an insertion below a gapped ancestor. Each becomes an explicit row in the node's messages. The row travels through the ancestors until it folds. This breaks the rule that ranges stay ranges.

Without terminal gap filling the effect is large. In the [locality report](../reports/2026-12-30-sparse-message-locality.md#terminal-gaps-and-explicit-rows), one mpox upward message held 6,477 explicit rows over two terminal gap runs, all with the same row per state. The first SPR round took 32.6 s, against 15.6 s with `--gap-fill only-terminal`. The default fill hides the cost for terminal gaps. `--gap-fill none`, genuine long insertions and internal gap runs crossed by a clade with data still reach it.

> [!IMPORTANT]
> **Fix required.** Represent a gapped range with data below as ranged groups. Key their rows by the state of the descendant that supplies the data, not by the node's gap. Take per-state counts over the range from `PathStates`, using the reading that serves insertions. Group by the combination of states when several children have data. Relabel ranged rows by child state in [edge pairing](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs) and `list_child_sites` as explicit rows are today. Never walk the range position by position.

Test a long run that one clade carries and its ancestors lack as a gap, with `--gap-fill none`, against the dense marginal and SPR oracles. Check per-state counts, explicit positions, likelihoods, posteriors and candidate scores. Widen the run at a fixed number of events and require no growth in explicit rows or per-site work.
