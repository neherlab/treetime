# Sparse reconstruction and observation overlays

The sparse [history](../../packages/treetime/src/partition/history.rs) stores root sequences and edge edits. [Output](../../packages/treetime/src/partition/history/output.rs) applies observation masks separately. Replaying reported substitutions alone can lose masked changes. Timetree snapshots share each root and keep overrides for internal nodes.

The open memory questions concern Fitch construction, sampled sequences and optional augur node sequences. Could the JSON writer consume the sequence traversal directly rather than collect every sequence? Check sampled output with the same seed and traversal order.

## Storage and replay checks

A comparison on `data/sc2/5100` (10,199 nodes, 29,903 sites) estimated 305 MB for one sequence per node plus 153 MB for emitted tips. The corresponding payload was about 2.2 MB for a root sequence, 26,300 substitutions, 121,980 unknown and gap ranges, and 2,510 ambiguous tip positions. These are storage estimates, not peak resident memory measurements.

On all 10,198 edges, each reported substitution was an actual difference between the emitted endpoints, and every difference between canonical residues had a reported substitution. Other differences involved masks, gaps or ambiguous residues. Check the endpoints of each edge separately: replaying only substitutions can propagate a stale residue down a masked path.

Compare FASTA, node data, Auspice and Nexus with the same inputs before and after a storage change. Include imputation and both `--sample-from-profile root` and `--sample-from-profile all` with `--seed 42`. The historical validation set also included four `wrong_reconstruction` alignments, including a 676-tip subset. Those inputs are not bundled. Check dense and sparse results separately against their respective baselines, and compare the two representations on deterministic cases. Record any existing differences separately.

## Leaner Fitch construction from an alignment

**Question:** Would releasing internal rows earlier reduce peak memory? See [kb/issues/M-ancestral-fitch-and-optional-node-data-store-full-sequences.md](../issues/M-ancestral-fitch-and-optional-node-data-store-full-sequences.md).

### Measure before changing ownership

Paths are relative to `packages/treetime/src`. In `partition/fitch/passes.rs`, attachment takes leaf sequences from `NodeSeqInput`. The backward pass allocates internal rows. The forward pass needs both. `ancestral/plan.rs` and sparse marginal conversion discard nonroot rows. Check other readers, especially model estimation. Leave dense and compressed builders unchanged.

With N leaves, I internal nodes and L bytes per row, the payload peaks near (N + I)L. Materialized input alone takes NL. The most this saves is about half the row bytes on a binary tree or one row on a star.

Measure live row capacities, sparse state, peak RSS and time at input, attachment, both pass peaks and conversion. Include concurrent partitions and workers. Stop if internal rows barely affect the process peak.

### Release child rows after the last read

- **Backward:** Check ownership in `scan_up`. Keep the scheduler and inheritance rules. All leaves are available by key, in any order. Combine all siblings together with the current range, disagreement and state-set routines to preserve plurality and ties
- **Replay data:** Keep state sets, gap and unknown ranges, indel decisions and observations. At variable sites save child letters that sets cannot recover, including those exposed by insertions without a usable parent reference. Check against the forward pass. Keep unknown runs intact
- **Memory:** Drop child rows after each merge. Retain one row per completed subtree until the parent consumes it. Allocate one parent row per active merge. Recycle a child buffer only if measurements justify the extra ownership and initialization work
- **Wide nodes:** Measure edge storage separately. Per-child lists can exceed dense storage. Try shared positions and compact letters. Reject a design that needs a second general sequence representation to break even
- **Forward:** Resolve the root and keep it. Copy the parent for each active child, restore exceptions and apply existing tie rules. Distinguish inherited missing letters from observed gaps. Reuse substitution, indel and composition routines. Emit edits once and free exceptions
- **Deep or parallel walks:** Count simultaneous copies. On a ladder one copy per level can erase the saving. If needed, try the enter/leave walk in `build/fitch_partition.rs` with one mutable sequence and reversible edits. Keep one resolution algorithm

### Acceptance

Compare with the current implementation on identical inputs. Require identical roots, chosen states, substitutions, indels and inserted letters, compositions, restored and imputed sequences and sparse conversion. Cover ties, a fixed child under an unresolved parent, missing clades, overlapping gap and unknown runs and partition-specific inheritance. Shuffle input and reverse sibling arrival without changing tree order.

Include a ladder and a star. Measure release time and peak RSS including input at one and four threads. Separate peak row count from replay storage. Keep the change only if total savings justify the extra state and traversal.

### Optional streaming

Try streaming only if input dominates and callers can release rows as they arrive. Map names to leaves. Count pending inherited children per parent and propagate each completed subtree through ready ancestors. Preserve duplicate, missing and unknown name checks. Compare ordered, shuffled and interleaved rows. With one sibling per pair first, no pair completes before half the input arrives. A star may retain every row. Support unsorted input without assuming memory scales with depth.
