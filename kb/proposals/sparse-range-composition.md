# Batched range composition for implicit Fitch sequences

Proposal, 2026-12-30. Based on `eb39639d5`. The [persistent index](../../packages/treetime/src/partition/storage/composition_index.rs) shipped first. The tagged batch reader remains an alternative to measure against indexed queries. The original path traversal is a test oracle for counts.

The [persistent composition index proposal](sparse-composition-index.md) brings the Stage 3 comparison forward after the saturation experiments. Keep the batched reader below as a comparator.

**Count all groups of a likelihood product in one ancestral traversal.** Keep the root composition index. Count local insertion slices directly and consider an index when repeated access justifies it. Pass sorted, disjoint intervals tagged with their output group to the implicit sequence reader. Return canonical counts per group, excluding explicit candidates. Start without a persistent index at internal nodes.

This belongs to sequence access. Counts depend on the partition, sequence history, reading mode and requested intervals. Branch lengths, substitution rates and likelihood fold tolerances do not enter the query. The [primitive investigation](sparse-likelihood-primitives.md) measures its cost. The [profile lifetime study](sparse-profile-lifetimes.md) measures how many such queries the representation generates.

## Why a general query

[SparseNodeObs](../../packages/treetime/src/partition/storage/sparse.rs) stores a whole-node composition and observation ranges. The [backward pass](../../packages/treetime/src/partition/marginal/sparse/backward.rs) derives subtree missingness from child evidence. Neither gives the nucleotide composition of an arbitrary intersection between a missing interval, a sibling table and a partition boundary. Different products subdivide the same interval differently.

[PathStates](../../packages/treetime/src/partition/marginal/sparse/path_states.rs) already indexes the root sequence with cumulative counts every 64 letters, sorts substitutions where needed and records the bounding span of edge edits. Its range reader works back from the node, resolving portions of the query and sending only the unresolved part farther up. Two costs remain.

1. [counted_groups](../../packages/treetime/src/partition/marginal/sparse/message.rs) calls `sequence.count_states` separately for each group. Disjoint ranges in one group are already batched. Different groups of the same product can repeat the same path walk.
2. A resolved `Part::Slice` goes through `add_state_counts`, which scans each letter of the slice. This matters for long insertions and for ancestral reads through deletions. The root block index also scans partial blocks. Its boundary cost is bounded, unlike a whole indel slice.

The [forward pass](../../packages/treetime/src/partition/marginal/sparse/forward.rs) already inherits counts on wholly missing ranges. Retain that reuse. The new query is for a newly formed layout, a subdivided range or a requested composition. It should not recount every inherited group.

## Contract

The caller supplies the partition-local node, the reading mode, the number of groups, a collection of half-open spans (start, end, group ID) and sorted unique explicit positions. Spans are disjoint across the whole product. Each group can own many separated spans. Gaps between spans are outside the query. Results are integer vectors in the alphabet's canonical order, including zero vectors for empty groups.

| Mode | Unknown observations | Deletion on the path | Use |
|---|---|---|---|
| States | Honor the unknown masks | Gap | Normal marginal product |
| Reference | Read past the unknown masks | Gap | Existing reference counts |
| Ancestral | Read past the unknown masks | Letters stored on the deleting edge | [SPR ReferenceSeq](../../packages/treetime/src/partition/marginal/sparse/placement.rs) |

In all modes an insertion supplies its own sequence on the inserted span. Sequence absent from every applicable ancestor has no invented reference letter. Count only canonical letters. Preserve the existing root semantics and use the partition's inheritance path. `non_char`, an unknown observation and an empty subtree are distinct concepts.

For example, suppose an ancestor carries ACGTACGT and a descendant deletes [2,6), whose deleted letters are GTAC. Assign [0,3) and [6,8) to group 0, [3,6) to group 1, and list position 4 explicitly. In A,C,G,T order the answers are

| Mode | Group 0 | Group 1 |
|---|---|---|
| States or reference, no other masks | (1,1,1,1) | (0,0,0,0) |
| Ancestral | (1,1,2,1) | (0,1,0,1) |

The explicit A at position 4 contributes to neither shared count. Its likelihood is handled by the explicit candidate path. If the deleted sequence records a substitution relative to the root, the deleted letters take precedence.

**No per-site fallback.** Keep ranges as intervals through every production path. An unsupported layout can use repeated indexed range queries. It may never be answered by calling a point reader at successive positions, by manufacturing singleton spans or by materializing a node sequence. Visiting genuine sparse edits and listed positions is allowed. A direct scan of a stored insertion slice to establish counts is allowed. Dense expansion is restricted to independent small tests.

## Stage 1. Index the literal sources

[Implementation and measurement issue](../issues/N-sparse-literal-range-counts.md)

Give each immutable sequence source an operation that returns the vector of canonical counts in [a,b). Use it for root sequence and indel fragments. A resolved piece must retain its source identity and local offset. A borrowed subslice alone loses the offset needed for an indexed query.

**Local insertion counting.** Once a piece resolves to an already stored insertion, read its requested slice directly into a fixed-size count vector. Access the contiguous letters locally, skipping genuine listed exceptions exactly once. Keep the interval and return aggregate counts. No point lookups through ancestry, per-letter keys, events or likelihood evaluations are needed. Do not rescan the whole insertion for each clipped overlap. If a whole-slice count is already known and remains valid, reuse it.

Use the direct scan as the baseline for short or rarely queried inserts. Measure the total cost of scanning versus building and querying an index by slice length, reuse frequency and fragmentation. Include allocation and index lifetime. Leave the crossover open until measured. Indexing insertions is optional and does not block batching.

For DNA, try one 64-bit mask per canonical letter per 64-position block. Add a cumulative count vector at each block boundary. Reading a prefix requires the cumulative vector plus population counts of the masks below the offset in the final block. Subtract two prefixes to answer a range, including a range wholly within one block. Handle the exact end of the sequence without touching a nonexistent next block. Unknown and gap symbols set no canonical bits.

- For 200,000 positions, 3,125 blocks and four states, the masks require 100,000 bytes. Cumulative counts need about 100,000 more with 64-bit counters or 50,000 with checked 32-bit counters. The current cumulative-only index uses about 100,000 bytes on a 64-bit host. Measure the extra storage, including per-fragment metadata.
- For the indexed variant, pack short DNA fragments into a single mask block without a separate prefix allocation. For a large alphabet compare per-state masks with a sorted occurrence list per state, using two binary searches per state. Both answer subranges without a length-dependent scan. Count a constant fill arithmetically.
- When indexing is worthwhile, index immutable indel payloads once per owning sequence snapshot. Reuse an existing index when the same source slice is referenced repeatedly. Never build a fragment index inside the product loop. Measure the cost of indexing fragments never queried. If construction dominates, build alongside the creation of the literal payload and share its lifetime.
- Keep a separate one-group path through the same indexed reader. Do not route the sparse batch through the current dense `Seq` implementation of `NodeSeq`, which enumerates positions. An adapter needing range counts from a materialized sequence should construct its index at setup.

Benchmark root queries against current `BlockCounts` separately from the gain on long indels. The packed root layout is a design candidate. The caller requests aggregate counts under either implementation.

## Stage 2. Resolve tagged ranges in one walk

[Batch query issue](../issues/N-sparse-state-query-cost.md)

1. At `counted_groups`, assign IDs in the existing spec iteration order. Keep the factor selections and ranges needed by both `combine_messages` and `site_rows`. Sort compact references to the intervals by position, or emit tagged spans from the boundary sweep when available. Group iteration order alone is insufficient because one group can recur after another.
2. Merge the sorted explicit positions into the span stream. Cut out each listed position once, ignoring positions outside the query. A group covered entirely by listed sites returns zero. Do not also subtract these positions in the source index. Keep the caller's original ranges intact for later explicit-site folding.
3. Start at the requested node with the unresolved union. Follow the existing `PathStates::overrides` precedence. At each nonroot node apply unknown masks for States, then overlapping indels in reverse edge order, then remaining substitutions. Resolve only previously unclaimed portions. Skip irrelevant edit spans after handling the masks. Stop when all requested positions have a source or the partition root is reached.
4. Return disjoint pieces tagged by source and offset, including the untouched root portions. The current claim order is by ancestry, so sort pieces by coordinate before intersecting with the tagged spans. A piece serving several groups contributes one count vector per intersection. Translate global endpoints into source-local coordinates before querying. Omit noncanonical fills.
5. Accumulate counts by group ID. Replay specs in the original order with their count vectors. Leave message normalization, explicit site handling, output folding and log-space division unchanged. Make the batched operation available through `NodeSeq` and explicitly delegate `ReferenceSeq` to ancestral reads.

The first prototype can reuse the current union resolver. Instrument `claim` and `range_difference` because rebuilding a large unresolved vector once per indel can dominate. If needed, sweep disjoint edits and spans per edge, preserving precedence for overlapping events. Do not scan every span at every ancestor simply to discover an empty intersection.

### Bound the working set

[Group construction](../../packages/treetime/src/partition/marginal/sparse/message.rs) currently limits stored factor selections and streams later spans. Collecting the entire iterator could undo that protection at wide polytomies. Bound batches by stored factor entries and interval references. Emit each completed batch in order and release its scratch storage. If one spec exceeds the budget, count its existing ranges in indexed chunks and sum into one vector. This makes one traversal per batch the practical target. Zero groups need no setup and one group should bypass the sorting machinery.

With G groups, S spans, E listed exceptions and H ancestors, today's path can visit up to G × H ancestors. A single batch visits at most H. This is a bound on ancestor visits only. Charge sorting, interval intersections, fragment creation, state-vector width and repeated edits separately. Measure the worst case of many disjoint spans with edits in nearly every gap.

## Stage 3. Consider checkpoints only if depth still matters

[Implemented index and remaining experiments](sparse-composition-index.md)

If deep or frequently queried paths remain expensive after batching, compare the following designs on the same trace.

| Design | Query | Main cost |
|---|---|---|
| Root and local literals only | Resolve changes to the root once per batch | Repeated depth on later products |
| Sparse checkpoints | Resolve to the nearest valid checkpoint, then query its sparse corrections | Construction, memory and refresh of selected nodes |
| Persistent tree over sequence blocks | Subtract two prefix counts over a shared tree of block totals | Path copying, indel range updates and pointer chasing |

For a substitutions-only checkpoint v, store sorted positions where the final state differs from the root. Each event adds one count for the final letter and removes one for the original letter. Let Dᵥ(x) be the signed cumulative correction strictly before x. Then

$$
C_v([a,b)) = C_{root}([a,b)) + D_v(b) - D_v(a).
$$

Collapse recurrent changes by position and cancel reversions. Use checked signed corrections and validate nonnegative final totals. For masks and indels store disjoint interval replacements referencing indexed sources or fills. Use cumulative deltas for complete replacements and indexed differences for the two clipped ends. Never represent a long deletion as one correction per base. A checkpoint must answer the requested reading mode or defer to the indexed ancestor walk. A checkpoint of observed counts alone cannot answer an ancestral query.

Choose checkpoints by measured query volume, depth and accumulated edits. Compare a memory budget against saved traversals. A high-degree node is a candidate only if products actually query it often. For a persistent tree, share unchanged paths, replace entire covered blocks with indexed source views, and charge partial-block updates and retained versions. Defer this design unless checkpoints exhibit a measured space or refresh problem.

## Ownership and changes to the tree

[Backward](../../packages/treetime/src/partition/marginal/sparse/backward.rs), [forward](../../packages/treetime/src/partition/marginal/sparse/forward.rs) and [round search](../../packages/treetime/src/partition/marginal/sparse/rounds.rs) construct path readers separately. Start with immutable index ownership scoped to a partition snapshot. Report repeated builds across these callers. Share across unchanged snapshots only when the sequence, alphabet, coordinate system and inheritance are known to agree.

A pure branch-length or model fit with unchanged state history leaves composition valid. A changed root, rerooting, topology move, updated Fitch states, masks or indel payloads can invalidate paths and descendants' checkpoints. Start with fresh readers for accepted changes, keep rejected trials isolated and compare against a fresh rebuild before attempting incremental invalidation. The [edit-time RootCounts](../../packages/treetime/src/partition/marginal/sparse/regraft.rs) supports mutable updates and has different counting requirements. Keep it separate initially.

## Verification and decision

- Compare every per-group, per-letter integer with the original reader and a small independent materialized test oracle for all three modes. Verify that splitting, permuting or joining equivalent spans preserves totals. Cover empty groups, adjacent boundaries, exact 64-position endpoints, clipped indels, substitutions before deletion, insertion after deletion, ambiguous calls, roots missing data, multiple inheritance paths across partitions and all-listed groups.
- Exercise both message construction and fitting-row collection. Compare normalized rows, per-message log likelihoods, fixed candidate scores, fitted gains and accepted batches with the [path-state properties](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_prop_path_states.rs) and [dense SPR oracle](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_placement_dense.rs). This change is exact. Preserve reduction order.
- Increase a queried deletion from 100 to 10,000 to 1,000,000 letters with constant boundaries and sparse exceptions. Separate source construction from repeated queries. Count point reads, interval queries, bytes allocated and path visits. Require zero length-dependent per-site work or scratch space in the query. Vary group count, tree depth, edit density and the number of intervals independently.
- Use the [one-thread protocol](sparse-likelihood-primitives.md#establish-a-reproducible-baseline) on SC2 and mpox 500, plus RSV and Ebola controls. Replay identical layouts for the present reader, indexed single queries and indexed batches. Report setup time and memory, ns/interval, ancestor visits per product, allocations, pass time and first-round search time. Include both common small products and the largest polytomies.
- Publish the break-even number of groups per batch and the share of products above it. Retain the indexed single-query path for small products if it wins. Investigate checkpoints only when residual traversal time justifies their construction and refresh costs.
