# Release failed SPR trials before building the next batch

In `packages/treetime/src/partition/marginal/sparse/rounds.rs::Refined::round`, the closure stores every applied trial in `result`. If halving retries, the previous trial stays live throughout the next call to `self.applied`. The original, the failed trial and the new working copy can overlap. On a first attempt, `self.partitions.clone()` also clones the forward and backward edge maps. `regraft.rs::MoveBatch::finish` discards those maps and seeds new reconstructions before the marginal pass.

Drop the previous result at the start of a retry or have the acceptance helper return only the accepted trial. Construct a batch directly from the partition, model, required node state and layout without cloning obsolete marginal edges. Preserve the original until acceptance.

> [!IMPORTANT]
> **Investigation required.** Measure peak live allocations and RSS for a successful batch, forced halving and complete rollback. Separate shared profile backing storage from owned maps. The lifetime overlap does not establish a fixed RSS multiplier.

Force at least two retries, check that only one trial lives alongside the original, and compare the resulting graph, branch lengths, partition layouts, indel identities and likelihood against the existing rebuild tests. Verify exact rollback on failure.
