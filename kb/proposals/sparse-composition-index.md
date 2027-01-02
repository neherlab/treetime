# A persistent composition index for sparse Fitch sequences

> [!NOTE]
> Implemented through shared snapshots. [CompositionIndex](../../packages/treetime/src/partition/storage/composition_index.rs) stores persistent blocks. [PathStates](../../packages/treetime/src/partition/marginal/sparse/path_states.rs) can upgrade to full reading modes lazily. The open experiments are [incremental refresh](../issues/N-sparse-composition-refresh.md) and [combined sweeping](../issues/N-sparse-composition-sweep.md). The stages below describe the original design.

Proposal, 2026-12-30. Source baseline `6fb5af6c5`. The saturation experiment is on `sparse-spr-saturation` at `54f41a491`.

**Make interval composition a property of the sparse sequence representation.** A caller supplies a partition, node, reading mode and interval. The answer is a vector of exact canonical letter counts. A product can query a new intersection without reconstructing the node, walking to the root or preparing a batch. Unchanged sequence regions share storage between nodes and across accepted edits. Rejected placements only read the index.

Start with a shared immutable index built at the conversion from Fitch to sparse inference. Test it on fixed queries before changing any grouping or folding logic. Prove refresh against a full index rebuild before enabling incremental updates. The [earlier proposal](sparse-range-composition.md) describes an alternative that batches queries along one path. This proposal brings the persistent index forward for direct comparison. Batching remains useful if successive queries can reuse the same traversal.

The [profile simplification proposal](sparse-profile-simplification.md) uses indexed intersections to remove layout boundaries after likelihood multiplication and propagation.

## Motivation and limits

In the [primitive measurements](../reports/2026-12-30-sparse-primitive-costs.md), range counting took 11–17% of search on mpox, SC2 and Ebola, and 3.5% on RSV A. The [saturation experiment](../reports/2026-12-30-sparse-polytomy-saturation.md) removed over 98% of the groups in wide full and direct outside products on mpox. It still needed counts for the likelihood corrections and the remaining divisions and attachments.

A follow-up single-thread profile of the saturation worktree gave these inclusive shares of samples in `Refined::search`. The release test binary predated the final commit by several minutes. These are a sizing estimate for the experiment.

| Input | Search | Samples | NodeSeq count_states | Eager group_specs | Saturation including counts |
|---|---:|---:|---:|---:|---:|
| mpox 500 | 10.3 s | 8,093 | 15.5% | 20.2% | 4.4% |
| SC2 500 | 2.7 s | 2,103 | 12.8% | 11.1% | 0.3% |
| Ebola 362 | 1.9 s | 1,511 | 17.8% | 22.0% | 0.4% |

One first round per input, fitted trees, JC69, radius 10, slack zero, Linux perf sampling user cycles at 799 Hz with frame pointers. Shares can overlap. On mpox 141 of 1,257 count samples were in saturation. Most counts therefore serve other operations. Halving the cost of all count queries at that mix would save about 8% of search before index setup. Measure grouping separately. A reduction in group count alone cannot establish an index speedup.

## Where the index enters

| Route | Existing construction | Integration |
|---|---|---|
| Supplied tree and alignment | [Fitch passes](../../packages/treetime/src/partition/fitch/passes.rs) resolve states, masks and edge events | Consume the completed partition in its own coordinates. |
| Native builder, unsplit encoded samples with full inheritance | [PartitionWalk](../../packages/treetime/src/build/fitch_partition.rs) runs Fitch on compressed columns, restores the root and emits full-coordinate edge edits and observations | Consume that final partition. Skip the transient compressed Fitch tree and the native search's temporary Mat. |
| Split inputs or restricted inheritance | [Partition assembly](../../packages/treetime/src/partition/split.rs) can take the inherited Fitch route even for encoded leaves | Follow the partition's inheritance and site order. Never index concatenated input offsets or use total genome length to bound a local query. |

The common boundary is [PartitionFitch::into_marginal_sparse](../../packages/treetime/src/partition/fitch/partition.rs). At this point the root sequence, node observations, edge substitutions and indels are available. Build from those alone. No extra Fitch pass, alignment read or full child sequence is required. Fitch-only jobs need not allocate an unused index.

Put the implementation under partition storage, alongside [SparseNodeObs and SparseEdgeObs](../../packages/treetime/src/partition/storage/sparse.rs). Let the sparse sequence snapshot own the index and expose borrowed node views. Initially pass an explicit snapshot alongside the partition in the benchmark harness. For production, encapsulate the owner and mutation boundary before caching across calls. The current [partition fields](../../packages/treetime/src/partition/marginal/sparse/partition.rs) are public and several callers construct partitions directly. A cache keyed only by node ID or a lazy cell surviving arbitrary field writes would be unsafe. Audit constructors and writers, including tests and any public struct literals, before changing that API.

The [backward pass](../../packages/treetime/src/partition/marginal/sparse/backward.rs), [forward pass](../../packages/treetime/src/partition/marginal/sparse/forward.rs) and [round search](../../packages/treetime/src/partition/marginal/sparse/rounds.rs) currently construct PathStates separately. Share one index across them and across fits. Continue using PathStates for edge change lists, actual letter reads and candidate labels. Remove redundant root count construction only once all production count callers have migrated.

## Query contract

Use half-open intervals in partition-local coordinates. Return a small integer vector in the alphabet's canonical order. Expose single-interval and sorted range-union queries, with sorted unique explicit exclusions for the latter. Normalize overlapping input ranges once as the current reader does. An empty interval or fully excluded group returns zeros. Check bounds and arithmetic. The sum can be smaller than the covered length.

Match [PathStates::overrides](../../packages/treetime/src/partition/marginal/sparse/path_states.rs) in each mode.

| Mode | Unknown at a nonroot node | Deletion | Unresolved position at the root |
|---|---|---|---|
| States | Mask after applying edge edits | No canonical count | Use root sequence |
| Reference | Inherit through unknown | No canonical count | Use root sequence |
| Ancestral | Inherit through unknown | Use the deleting edge's stored letters | Use the querying node's readable insertion source where present, then root sequence |

An insertion supplies its literal in all three modes, subject to masking. A later substitution supersedes an inherited state. On one edge, apply substitutions first, then indels in stored order, so the last covering indel wins. Retain the separate ThroughDeletions reading used for parsimony changes. It lacks the descendant-source rule of Ancestral and does not need its own index until a count consumer exists.

For example, let the root carry ACGT. A substitution at position 1 changes C to T. A later deletion of [1,3) stores TG, and the child masks [3,4) as unknown. On [0,4), in A,C,G,T order, States gives (1,0,0,0), Reference gives (1,0,0,1) and Ancestral gives (1,0,1,2). Listing position 1 removes one T only from the last answer. Inferring the deleted letters directly from the root would give the wrong answer.

Keep interval composition separate from subtree no-data masks and likelihood table ownership. Existing whole-node composition also tracks noncanonical characters. Keep it for existing callers. Only compare its canonical projection with the corresponding observed view where those semantics agree. Some [existing fixtures](../issues/N-sparse-composition-cache-has-no-consistency-check.md) deliberately inject edge indels without updating node counts. Use internally consistent histories for this check.

**Keep ranges as ranges.** Never answer a long range with successive state lookups, synthetic singleton events or materialized node sequences. Source construction may read an existing literal once. A short, explicitly stored insertion may be counted directly over the requested slice. Index long literals and deletion payloads. Exclude genuine listed candidates once by merging their positions with the queried ranges, initially counting the intervening intervals. Preserve the original table ranges for later folding. If exclusions dominate, benchmark subtracting their indexed states or reusable per-block masks. Never subtract a candidate's most likely likelihood label in place of the queried mode's state.

## Data structure to prototype

Use a persistent balanced binary tree over 64-position blocks. All versions have the same partition-local coordinate system. A node handle identifies a version, independent of its current graph parent. Share identical handles between modes and between unchanged parent and child sequences.

- **Indexed literal.** For DNA store four 64-bit masks per block and cumulative canonical counts at block boundaries. A prefix uses the cumulative vector and masked population counts in the last block. A range takes two prefixes. Handle zero length, exact block endpoints and the partial final block. Use checked counters. Support other alphabets through canonical-width masks or occurrence lists, with a benchmark for larger alphabets.
- **Uniform interval.** One descriptor represents a noncanonical fill, a constant state or a slice of an immutable indexed source with an offset. Its aggregate can be calculated without visiting its blocks. A long replacement occupies a bounded set of tree fragments. Reference immutable source storage directly or own its packed masks. A mutable edge key and indel ordinal alone cannot identify a retained literal after edge rewrites.
- **Branch.** Store child handles and canonical totals. A fully covered query reads the totals. A partial query descends only at the two boundaries. Split a uniform descriptor lazily only along edited paths.
- **Edited boundary block.** Compose masks for a clipped source slice with the previous masks, clearing the destination bits before inserting the replacement. An unaligned slice can span two source blocks. Substitutions set one position. No sequence-sized scratch buffers.
- **Ownership.** Start with immutable reference-counted nodes and borrowed reads. Copy only edited paths, reusing untouched children. Batch edits to one block before rebuilding its ancestors. Compare a compact arena with integer handles if allocation or cache misses dominate. Include retained old versions and reclamation in the measurement.

For length L and fixed alphabet width, the tree height is about log₂(ceil(L/64)). At 200,000 bases there are 3,125 blocks and at most 12 binary levels. The DNA root masks cost 100 kB and 64-bit boundary counts about another 100 kB. A single point edit may copy 12 branches plus one block. At an illustrative 64 bytes per branch, 100,000 independent edits would consume about 77 MB in branches alone before sharing, leaf data and allocator costs. Measure actual sizes and unique nodes. This is the main risk to the design.

An interval query and a contiguous replacement from an already indexed source each take O(height + 1) tree work at fixed alphabet width. New literal indexing costs O(literal length) once. Count each disjoint range and each listed cut separately. These bounds exclude finding changed intervals, updating descendant sources and reclaiming old versions. No bound on total work per topology move follows from the cost of one replacement.

## Building the versions

1. Extract the inheritance traversal and insertion-source rules from PathStates into a shared helper. Use the same ordering of children, indels and covered ranges as `collect_sources` and `collect_readable`. Keep an independent reader in tests. Start with one root literal per distinct root sequence. Ignore graph nodes outside the partition.
2. Build States and Reference in inheritance preorder. Start each child from the respective parent version. Apply edge edits and then the child's unknown mask to States. Reuse the parent handle for an unchanged view. Reuse one result when inputs and edits agree. Preserve the root's actual sequence semantics.
3. For Ancestral, carry eligibility for the root fallback. Initially every position is eligible. A path substitution or indel consumes eligibility on its span, even when the resulting letters equal the root. Unknown masks leave eligibility unchanged. Store this as a shared interval set or an extra bit plane with all/none summaries. Equal counts alone cannot establish equality of versions.
4. At the root overlay its selected descendant sources. At each child inherit the parent's ancestral version, apply edge edits using stored deletion letters, then overlay the child's own selected sources only on still-eligible intervals. The inherited sources already cover other eligible positions. A replacement by a descendant source leaves eligibility intact for a nearer source lower down. This reproduces the reader's lookup at the origin after all path edits have claimed their positions.
5. Verify per-mode equivalence before sharing across nodes. When no descendant sources exist, skip eligibility storage in the initial immutable implementation. Introducing the first source after an edit then requires recreating eligibility or rebuilding the snapshot.

A gapped root illustrates the dependency. If two children insert different strings on overlapping ranges, the existing deterministic source order selects the root's readable letters. An unedited sibling can inherit that selection. A child with its own insertion uses that insertion. Moving the selected source can therefore change the sibling's ancestral counts even if its observed sequence, its edge edits and the root's observed sequence are unchanged.

## Updating the representation

Treat the graph, sparse observations and index as one published snapshot. Model parameters, branch lengths, likelihood folding and candidate selection leave all versions valid. A tentative placement borrows them. A tentative batch with actual tree edits owns a private version map and shares unchanged index nodes. Discard the trial map on rejection. Publish a successful graph and its matching partition versions together.

### First correct implementation

Keep the edit-time [MoveBatch and RootCounts](../../packages/treetime/src/partition/marginal/sparse/regraft.rs) intact. They support mutable root updates and count symbols outside the canonical alphabet. During a batch, mark the trial index unavailable before the first write. Each successive move uses the existing edit reader on the current trial tree. After `MoveBatch::finish`, rebuild once from the final graph and final observations, before the first indexed read. A trial requiring rescoring needs its own valid index even if ultimately rejected. A fixed-tree search needs no rebuild.

Apply the same full rebuild rule to [rerooting](../../packages/treetime/src/partition/marginal/sparse/reroot.rs), pruning, collapse, resolution, mutation hoisting and merging, changed inheritance, partition reslicing and direct Fitch replacement. Route changes through an explicit edit boundary. Include changes to the graph that alter inheritance or source order even if observation values compare equal. For an unsupported edit, rebuild the index from sparse inputs. Never silently read a stale version.

### Incremental refresh

Once rebuild cost is measured, record changed nodes, old and new inheritance parents, edges, source literals, masks and root intervals in the batch. Include the attachment, both ends of the split target, pendant, suppressed parent, surviving sibling, and all observations rewritten by `refresh`, `rewrite` and `walk_down`. Key work by partition. Keep old parent links until changes on both paths have been processed.

1. Remove retired handles. Initialize a new attachment from its final parent and actual resolved upper edge. Shared mutations placed on that edge affect the new vertex. Recompute the changed incoming transformations of the target child and reattached subtree. Never assume the upper edge is empty.
2. Refresh descendant insertion sources bottom-up along both old and new ancestor paths. Include changed non-character masks and edge ordering. Stop when the effective selected source spans and their contents are unchanged. A change in an unselected source still belongs in the underlying edge data for future edits.
3. Refresh versions top-down from affected roots and independent dirty seeds. Propagate changed intervals through each child's edits and masks. Recompute fallback eligibility and local overrides. If a selected source changed, visit other inheriting branches too. Reuse a detached subtree's versions when its effective inputs are unchanged.
4. Stop at identical handles or exact equality of affected masks, state content and fallback dependencies. Equal aggregate counts can hide AC versus CA. Equal current letters can hide different fallback eligibility. Continue processing independent dirty seeds below a stopped branch. When equality is expensive, conservatively continue down the affected branches.
5. Recompute a clean snapshot in tests and compare every mode. Keep full invalidation for root changes, rerooting and complex edits until each has independent coverage. Release obsolete snapshots after readers finish. Track memory after many accepted and rejected rounds.

No constraint requires maintaining an index inside the native Mat refinement loop. If the index pays for itself during construction, a later optimization can feed the same builder from the native forward walk once coordinates and indels are final. Measure the opportunity to replace the unknown-range scan in `enter_child` separately, including its noncanonical accounting.

## Integration and experiments

| Step | Deliverable | Decision |
|---|---|---|
| 1 | [Trace and prototype](../../packages/treetime/src/partition/storage/composition_index.rs) immutable source blocks and persistent replacements. Replay real queries, including explicit exclusions, in their original order. | Compare current reader, indexed root plus batched traversal, persistent versions and selected-node checkpoints if memory is high. |
| 2 | [Build and share](../../packages/treetime/src/partition/marginal/sparse/partition.rs) all views from both Fitch routes. Route PathSeq count methods and ReferenceSeq through the snapshot. Start with rebuild on edits. | Check exact counts, setup, peak memory, passes and search. Keep the existing reader as a test oracle. |
| 3 | [Refresh after edits](../issues/N-sparse-composition-refresh.md) using the same version operations. | Compare full rebuild and incremental refresh, including unproductive trials. Keep the simpler implementation where refresh is cheap. |
| 4 | [Evaluate combined sweeping](../issues/N-sparse-composition-sweep.md) independently on the saturation branch. | Separate the value of cheap counts from eliminating the second sweep. |

First change only the count provider for [counted_groups](../../packages/treetime/src/partition/marginal/sparse/message.rs), fitting-row collection and the placement reader. Preserve normalization, fold decisions, explicit labels, inherited forward counts and floating-point reduction order. Leave genuine likelihood exceptions explicit. Do not convert a range into explicit likelihood rows.

For a later saturation experiment, maintain the off-diagonal bound and the per-state diagonal log correction as arm boundaries change. On a saturated span multiply the correction vector by that span's composition excluding listed sites. On other spans emit the ordinary factor selection. Preserve missing-factor precedence, excluded positions, divisor spread and the grouping memory budget. This trades per-arm intersection queries for per-span queries. Measure both because fragmented inputs can favor either approach. Reordered floating-point accumulation requires a separate score check.

## Verification and acceptance

- For small generated trees compare every interval at every node in each mode with the [path reader properties](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_prop_path_states.rs) and an independently materialized test oracle. Include 0, 1, 63, 64, 65, exact ends, multi-block slices, ambiguous symbols, overlapping edits, reversions, disjoint masks and all-listed groups. Test equality of counts under splitting and joining disjoint intervals.
- Exercise both native sample handoff and supplied-tree reconstruction on fixed trees, with split and inherited partitions. Compare each to its own resolved Fitch history. Different valid tie resolutions can produce different sequences. Test gapped roots, competing insertions, replacement of a selected source, hidden path edits, substitutions before deletion, and rerooting through an indel.
- Compare incremental and fresh indexes after each move in randomized test batches, including parent suppression, root change, repeated edits to one edge, discarded trials and branch-length-only fits. Verify the original snapshot remains unchanged. Compare every candidate score with the previous count provider and the [dense placement oracle](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_placement_dense.rs), then fitted gains and acceptance. Require exact integer agreement and unchanged scores for the provider-only switch with identical reduction order.
- Repeat the [primitive protocol](sparse-likelihood-primitives.md) on mpox 500, SC2 500, Ebola 362 and RSV A 1000, one thread, alternating matched release binaries. Use a warmup and at least five measured first rounds per variant. Keep topology, fold settings, saturation and fit options fixed. Separate tracing from elapsed-time runs. Measure native construction and supplied-tree handoff separately.
- Record queries by caller, mode, degree and depth, intervals and exclusions per call, repeated endpoints, median and tail latency, unique blocks, copied paths, source bytes, allocations and peak RSS. Report build, first and repeated pass, search, apply, trial rebuild and incremental refresh times. Compare total elapsed time for one pass, one round and several rounds. Divide additional setup time by savings per unchanged round to estimate break-even where savings are positive.
- Scale a deletion from 100 to 10,000 to 1,000,000 letters at fixed boundaries and sparse edits. Separate one-time literal construction from repeated queries. Require zero width-dependent point lookups, explicit rows and scratch space. Vary depth with identical queried content. Report long insertion scaling separately from the short local scan.
- Adopt persistent versions only if the end-to-end improvement exceeds run variation at an acceptable measured memory cost. If copying dominates, compare indexing only frequently queried nodes with sparse checkpoints. If grouped boundary handling dominates, prioritize the sweep independently. Publish negative results alongside successes.
