# Where an insertion becomes explicit in sparse messages and SPR

Investigation on 2026-12-30 at `b37e29d6d` with the local test fixtures. See the [original observation](2026-12-30-sparse-message-locality.md#terminal-gaps-and-explicit-rows). There are two separate expansions. Both occur before a move has been accepted. A change to stored likelihood tables alone leaves the parsimony walk linear in insertion length.

## Marginal messages

An insertion is already stored as a range and its letter sequence on the edge. The first expansion in the likelihood calculation is at a vertex. Let M(v) denote the intersection of the children's no-data masks, and G(v) the node's non-character ranges minus M(v). A descendant supplies evidence on G(v) while the vertex has no canonical Fitch letter. G(v) may cover several consecutive ancestors of an insertion.

1. [candidate_sites](../../packages/treetime/src/partition/marginal/sparse/vertex.rs#L232) reserves one event per position in G(v) and inserts a gap key at each. [CandidateSiteEvents::finish](../../packages/treetime/src/partition/marginal/sparse/candidate_sites.rs#L27) allocates reference slots for every position times the number of factors. The table path in [with_group_specs](../../packages/treetime/src/partition/marginal/sparse/vertex.rs#L393) explicitly excludes the non-character mask and removes it from missing factor and layout ranges.
2. [own_state](../../packages/treetime/src/partition/marginal/sparse/backward.rs#L220) returns the gap. [combine_messages](../../packages/treetime/src/partition/marginal/sparse/message.rs#L337) applies sharing only when the key is canonical. Otherwise it stores an explicit row labeled with the most likely state. The input letter and the most likely state can differ. A tolerance change cannot fold this branch.
3. In the downward product the excluded child can be the only source of evidence. The vertex still uses M(v) for the whole subtree. Each position is processed even when the remaining factors are uninformative. [msg_to_child](../../packages/treetime/src/partition/marginal/sparse/forward.rs#L282) relabels explicit rows using the receiving child's state. [inherited_rows](../../packages/treetime/src/partition/marginal/sparse/forward.rs#L220) then carries explicit rows through entirely missing subtrees.
4. [Edge pairing](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs#L30) expects every explicit child site outside M(c) to be listed outside. The [posterior product](../../packages/treetime/src/partition/marginal/sparse/forward.rs#L376) builds its candidates directly from the two messages. [NodePosterior](../../packages/treetime/src/partition/storage/sparse.rs#L122) can currently find a stored explicit row without a canonical query key. A new ranged path must resolve that key for posterior lookup too.

Removing the initial loop alone would lose evidence. Removing the exclusion alone would still leave no canonical counts in the vertex composition for these positions. G(v) is also distinct from a subtree with no data. Treating it as missing can lose a descendant's entire contribution.

## Two additional paths during an SPR search

[collecting_obs](../../packages/treetime/src/partition/marginal/sparse/placement.rs#L212) already reads through deletions, recovers ancestral counts and leaves positions with no canonical ancestor in the gap mask. Placement products use an empty vertex no-data mask. These remaining gaps enter the same per-position candidate loop, including when the product is collected as fitting rows.

Independently, [insertion_changes](../../packages/treetime/src/partition/marginal/sparse/path_states.rs#L184) visits every position in each insertion and compares the parent read through deletions with the inserted sequence. When the upper state is a gap, every canonical letter differs. The resulting triples enter two paths.

- [edge_changes and cross_key](../../packages/treetime/src/partition/marginal/sparse/placement.rs#L245) merge the triples with substitutions. [walk_costs](../../packages/treetime/src/partition/marginal/sparse/placement.rs#L1599) uses the expanded lengths and position overlaps to compute parsimony cost, near-only and far-only counts and initial branch lengths. The likelihood walk also carries and updates these keys. Charging a single change per insertion would change the algorithm.
- [Candidate construction for placements](../../packages/treetime/src/partition/marginal/sparse/vertex.rs#L311) also calls `insertion_changes` independently. It discards noncanonical upper states only after building the list. At a reinsertion over an ancestral deletion, unequal canonical letters are real differences and must be retained.

The [range composition index](../proposals/sparse-range-composition.md) addresses counts within a source sequence. It does not by itself represent a source below a gapped vertex, pair different sources, or answer which positions cancel in two SPR keys.

## Measurements

I ran the two local ignored tests `print_gapped_range_explicit_rows` and `measure_gapped_ranges_with_data_on_data`, then extended them in an isolated source copy to classify sources, count key entries and measure longer inserts. Counts below are from a release build, one Rayon worker. The diagnostic examined existing explicit positions and individual positions in the small reference census to classify the current implementation. This is test instrumentation only.

### A true insertion below a gapped root

The [six-tip fixture](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_locality.rs) uses `(((A,B)n1,C)n2,(D,(E,F)n3)n4)root`, equal 0.001 lengths and JC69. Only A has the internal segment, with ten observed bases on each end. The tree and number of insertion events stay fixed.

| Insert length | Explicit rows up | Explicit rows down | Distinct probability vectors summed over messages | Edge change triples summed over edges |
|---:|---:|---:|---:|---:|
| 20 | 40 | 200 | 39 | 20 |
| 200 | 400 | 2,000 | 39 | 200 |
| 2,000 | 4,000 | 20,000 | 39 | 2,000 |
| 20,000 | 40,000 | 200,000 | 39 | 20,000 |

The upward messages from n1 and n2 each carry the whole insert explicitly. All ten downward messages carry it, including the side with no sequence below it. Distinct vectors count unique float bit patterns separately per message, ignoring labels and interval metadata. This is a measure of numerical redundancy, not a bound on the size of a replacement. The triples are the result of one call to `edge_changes` per edge, before repeated walk visits.

### The fitted trees mostly exercise a different case

Seed 1, 500 tips, JC69, fitted Newick and terminal gap filling as in the [locality report](2026-12-30-sparse-message-locality.md). A node-position is one alignment column at one node in G(v). Count an immediate child as informative if its subtree has data there, regardless of the child's own Fitch state.

| Quantity | SC2 | Mpox |
|---|---:|---:|
| Nodes / runs in G(v) | 49 / 121 | 118 / 458 |
| Distinct alignment columns | 74 | 387 |
| Node-positions | 582 | 4,646 |
| With one informative child | 498 | 3,656 |
| With multiple informative children | 84 | 990 |
| Without a canonical key when read through deletions | 0 | 0 |
| Explicit upward rows at these nodes / all explicit upward rows | 582 / 3,244 | 4,646 / 9,072 |
| Explicit downward rows sent from these nodes at these positions / all explicit downward rows | 3,457 / 31,024 | 14,213 / 69,067 |
| Insertion runs / sum of lengths on edges | 41 / 249 | 231 / 2,510 |
| Differences emitted by `insertion_changes` | 9 | 24 |

Every measured G(v) position was explicit in the node posterior and the upward message. Every corresponding outgoing downward message had an explicit row there. Counts exclude copies farther away and include positions that might still require a genuine exception. They measure exposure, not removable work. All these nodes had a parent. In the real fixtures `ancestral_gaps(G(v))` was empty everywhere. The two trees have many resolved gaps above observed sequence, but the existing ancestral reading recovers a letter at every one of them. The insertion reader still inspects the entire payload to find the few differences.

## Suggested implementation order

1. **Recoverable reference.** Reuse the ancestral key where it exists, as placement already does. Construct a likelihood-only view of G(v) with canonical counts and a separate set of unresolved spans. Keep M(v) and the original Fitch gap unchanged. Supply the view consistently to the backward, downward, posterior and fitting products, including factor masks, exclusions and child layout. Give an insertion a reference to its source and sparse differences established once, rather than comparing every letter on each visit. For counts alone, a direct pass over a stored insertion slice is acceptable. Confirm counts with the [range composition query](../proposals/sparse-range-composition.md).
2. **No canonical ancestor.** Carry the identity and offset of the descendant sequence source through gapped vertices. Where only one child provides evidence, its sequence gives the key even for a downward product excluding that child. In that product the evidence from the excluded child must remain absent. An identity likelihood vector can be shared across the interval, retaining its scale. Keep the source independent of the Fitch and posterior states.
3. **Overlapping sources.** Choose a deterministic reference on each overlap and preserve how each factor maps to it. Equal source spans can share the reference directly. Where they differ, use indexed joint patterns or sparse deviations. Independent nucleotide totals cannot distinguish aligned AC/AC from AC/CA. Do not unconditionally allocate the Cartesian product of all state sets. If every position has different evidence, account for that intrinsic complexity separately from expanding a uniform gap run.
4. **Carry ranges through SPR keys.** Represent a gap-to-source change by an interval and source offset. Preserve the number of changed positions, masked overlap counts, and cancellations across paths. Use range lengths where all letters differ from the gap. Compare distinct sequence sources via aligned differences. A pure gap-to-sequence run must not generate L point triples. Do not replace it with a single unit of parsimony cost.

The first step tackles both measured 500-tip cases. It leaves the true insertion fixture unsolved. Require both classes to pass before closing the problem. Test overlapping origins with different letters, a substitution followed by deletion and reinsertion, an uninformative outside, nonuniform frequencies, multiple partitions and rerooting. Compare explicit exceptions, edge-pair coverage, normalization totals, posteriors, resolved indels, all parsimony splits, fitted candidate scores and realized gains to the current small-tree oracles. At fixed range boundaries widen the unique insert and require stable counts of candidates, reference slots, explicit rows, point lookups and key entries after input setup.

The [regraft editor](../../packages/treetime/src/partition/marginal/sparse/regraft.rs) and [alignment indel assembly](../../packages/treetime/src/partition/marginal/sparse/alignment_indels.rs) also visit literal letters when updating or emitting sequence. Those costs are separate from repeatedly expanding a range during a marginal pass or rejected search. No likelihood error was established here.

## Review of the uncommitted read-through implementation

**High priority — keep both orientations ranged in this change.** The read-through build on b37e29d6d removes the expansion where an ancestor supplies a canonical letter. In [vertex.rs](../../packages/treetime/src/partition/marginal/sparse/vertex.rs), `ReadThrough::new` leaves spans with no ancestral letter in `non_char`. Then `candidate_sites` still allocates one event per position of each remaining span with data below. The real-tree census above does not justify deferring this case.

### Paired rooting experiment

I ran `measure_table_merging_on_data` and `measure_gapped_ranges_with_data_on_data` with the saved read-through test binary, one thread, JC69, both default folding and `SPR_EXACT=1`. Write either topology to `SPR_DIR/opt_pars.nwk` with length 0.01 on every edge. In `SPR_DIR/aln.fa` flank an internal run of length L with ACGT on each side. A and B carry ACGT repeated L/4 times. C through F carry gaps.

```text
(A,B,C,((D,E)Z,F)Y)X;
((A,B,C)X,(D,E)Z,F)Y;
```

Both fold settings gave the following explicit edge row totals and log likelihoods to the three decimals printed by the harness.

| L | Root | Gapped nodes with data below in the run | Up | Down | Log likelihood |
|---:|:---:|---:|---:|---:|---:|
| 20 | X | 0 | 0 | 0 | -39.854 |
| 20 | Y | 2 | 20 | 160 | -39.854 |
| 200 | X | 0 | 0 | 0 | -292.975 |
| 200 | Y | 2 | 200 | 1,600 | -292.975 |

Each rooting rebuilds Fitch on the same unrooted tree. The gap assignments can change. This demonstrates root-dependent storage cost. It neither isolates reversal of one fixed Fitch event nor establishes a likelihood error. When C also carries the run, both rootings kept zero explicit edge rows in exact mode.

### Implications for the implementation

- With no outside observations, the conditional outside likelihood is constant over states. Preserve its scale and apply the equilibrium prior once. No sequence source is needed for that factor. Use the informative side's counts for pairing. A stored Fitch insertion slice can be scanned locally for counts. Keep informative profiles available to subsequent products and SPR.
- Where the outside has evidence, intersect the groups over their actual spans. [Edge pairing](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs) currently selects the subtree table at the first position and pairs rows by equal state label. Ensure a common layout and key before this step, or explicitly pair by joint counts. Equal marginal counts alone cannot establish correspondence. Test partial overlaps, aligned AC/AC versus AC/CA, and exclusion of the only informative child.
- **High correctness risk pending a reproducer.** In `candidate_sites`, a missing parent reference uses `parent_state`, which returns a Fitch gap on insertion. When the ancestral and inserted letters agree, `insertion_changes` supplies no override. If the upward site folded, the outside row can remain shared and a sibling can reintroduce the candidate. A gap reference then suppresses that row in both `combine_messages` and `site_rows`. Resolve the reference from the informative message's key, keeping the evidence mask separate. Test a dissenting child under a polytomy with default folding against dense downward messages and scores.
- **Medium performance concern.** Both `candidate_sites` and `list_child_sites` call `insertion_changes` before filtering noncanonical upper letters. A true insertion produces L temporary triples that these callers discard. Compute canonical differences once per edge and preserve gap-to-source spans in [SPR keys](../issues/M-sparse-insertion-walk-keys.md).

Add the paired fixture as a regression with both a fresh reconstruction and rerooting an existing reconstruction. Check likelihood against dense at full precision, compare corresponding edge likelihoods and equivalent SPR placements, and require bounded explicit rows and walk key entries as L grows. Identical table layouts across rootings are unnecessary.

## Follow-up review of the source-based implementation

I compared the saved `tt_before_test` and `tt_sources_test` builds on b37e29d6d. The source-based build fixes the paired rooting case above. Both rootings have zero explicit edge rows at both widths and the same printed likelihoods as before. The parent lookup now uses the likelihood key, and insertion changes are cached per construction of PathStates. The new rooting test checks compactness and agreement with dense.

### High priority — keep the likelihood key from changing the parsimony split

[collect_sources and collect_changes](../../packages/treetime/src/partition/marginal/sparse/path_states.rs) choose the first covering insertion in edge order and record differences against that source. This is useful for looking up likelihood rows. It also changes the keys that [walk_costs](../../packages/treetime/src/partition/marginal/sparse/placement.rs#L1567) counts. For example, a sole insertion can match its own borrowed key everywhere, removing all the formerly counted gap-to-letter changes. Two conflicting insertions can assign changes to different edges depending on which source is chosen. The zero-arm shortcut uses the resulting split to constrain fitting.

Reproduce using `measure_single_move_gains_on_data`, one thread, default search settings, `SPR_EXACT=1`, `SPR_SLACK=0`. Put the following tree in `SPR_DIR/opt_pars.nwk` and the alignment in `SPR_DIR/aln.fa`.

```text
((A:0.01,B:0.01,C:0.01)X:0.01,(D:0.01,E:0.01)Z:0.01,F:0.01)Y;
```

```fasta
>A
CCAACAAAAAAAAAAGGTTT
>B
AAAACTTTTTTTTTTGGTTT
>C
AAAAA----------GTTTT
>D
AAACC----------TGGGG
>E
CCACC----------TGGTT
>F
ACACA----------GGTTG
```

| Build | Zero arms | Candidates | Gain on edge 4 to edge 0 |
|---|---|---:|---:|
| Before | on | 16 | 43.938109 |
| Sources | on | 12 | 8.128483 |
| Before | off | 19 | 43.938109 |
| Sources | off | 19 | 43.938109 |

All four gains match the individually applied moves to within 1e-12. Default folding reproduces the decrease. Raising slack to 30 alone leaves the lower gain. This is a change in search behavior. The best candidate left in the new default search gains 43.219244, so the per-move difference overstates the loss in the best available move.

Use separate range-aware parsimony bookkeeping for [the original cost and split semantics](../issues/M-sparse-insertion-walk-keys.md). Test costs, split lengths and fitted gains under sibling permutations and both orientations. If changing the cost is intentional, define the rule independently of the source used for storage and measure the effect on zero-arm decisions.

### Scaling and timing

- [likelihood_keys_of](../../packages/treetime/src/partition/marginal/sparse/sequences.rs#L32) materializes a point interval per gap and rebuilds the tree-wide PathStates when any gap remains. [leaf_posterior and node_posterior](../../packages/treetime/src/partition/marginal/reconstruction.rs#L455) can repeat that per request. Reuse the index over an output traversal, query only the needed ranges, and reuse the already reconstructed parent states in the leaf path.
- [collect_readable](../../packages/treetime/src/partition/marginal/sparse/path_states.rs#L217) copies inherited spans into each descendant even when no local override exists. K disjoint source spans at the root can therefore cost O(nodes × K) entries. Share unchanged lists and measure entries across both maps. The two marginal passes and the walk build their own indexes.
- Two overlapping sources with a real difference at every site still generate explicit changes. In the earlier paired fixture with A carrying all A and B all T, rooting at Y produced 180 and 1,800 explicit edge rows at lengths 20 and 200. This is a repeated joint pattern. Treat compression of such differences separately from the solved identical-source case.

One-thread `measure_table_merging_on_data` on the fitted inputs in `.out/claude-night` gave the following totals across both edge directions. Missing tables are the subset of downward tables within the child's no-data ranges.

| Input | Explicit before → sources | All ranged tables before → sources | Downward missing before → sources |
|---|---:|---:|---:|
| Ebola 362 | 28,583 → 3,938 | 5,898 → 17,910 | 5,317 → 17,032 |
| Mpox 500 | 78,139 → 29,056 | 11,899 → 21,541 | 9,716 → 18,212 |
| SARS-CoV-2 500 | 34,385 → 16,512 | 10,642 → 15,744 | 9,345 → 14,195 |

For Ebola, 10,519 of the 11,715 extra downward missing tables were inherited. In one instrumented search per build, `measure_walk_missing_ranges_on_data` counted 692,989 → 243,003 explicit candidate rows, 139,010 → 340,211 group specifications and 33,805 → 233,883 output tables across the four reported phases. Search took 1.26 → 1.61 seconds with nine candidates in both runs. The single instrumented pair describes the work mix and cannot establish a stable timing regression. Defer a singleton exception until a histogram by occupied positions per table in the walk separates true singletons from fragmented, multi-range profiles.

## Recheck of the separate parsimony keys

**The zero-arm regression above is resolved in the saved `tt_split_test` build.** With the shortcut enabled, edge 4 to edge 0 again gains 43.938109 among 16 candidates under exact and default folding. The paired rooting fixture still has zero explicit edge rows at both lengths. In 40 exact-folding variants of the conflicting-insertion fixture with randomized flanks, the original and revised builds returned the same candidate edge pairs. One fitted gain differed by 0.000012 at the six decimals reported. The focused test run passed 208 tests, including the new sibling-order check of costs and starting lengths.

Two costs remain relevant to the sparse representation.

1. [Walk::scored_at](../../packages/treetime/src/partition/marginal/sparse/placement.rs#L1607) calls `costs(radius)` again on every partition, including the rows-only pass that never reads the result. A fitted search reaching that pass now traverses the entire parsimony neighborhood three times per partition. Reuse the initial summed costs by target when assembling the final placements. The rows-only pass needs no cost lookup.
2. [collect_parsimony](../../packages/treetime/src/partition/marginal/sparse/path_states.rs#L330) restores the original cost semantics by emitting one triple per changed position. An isolated insertion of length L generates L triples even when likelihood rows stay grouped. Every PathStates constructor pays this cost, including the marginal passes. Keep the [range-key issue](../issues/M-sparse-insertion-walk-keys.md) open. Build parsimony data only for the walk and preserve lengths and masked overlaps when replacing triples with intervals.

Inherited source lists are now shared where a node has no local sources. Sampling reuses a single PathStates and gap queries use contiguous ranges. Individual leaf ambiguity queries can still construct their own index when parent gaps remain.

## Implementation

The reviewed fixes are in place.

- **Likelihood keys.** A node reads its Fitch letter, then through deletions above, then the nearest insertion source below, then the nearest sourced ancestor. Sources are collected bottom-up, and nodes without their own sources share their parent's list. Per-edge differences between a child and its parent's reading are cached once per PathStates.
- **Parent references.** Missing references in vertex products and posteriors resolve through the likelihood keys, not the raw Fitch gap. Posterior keys patch gap runs as ranges. Sampling reuses one PathStates.
- **Parsimony.** A separate per-edge list keeps the original cost semantics and is built only when the walk asks for it. Costs are computed once per search. Scoring takes each place's summed cost from that pass, and the rows-only pass runs none.

Tests in `test_read_through` check a deletion-gapped run with data below, an insertion under both rootings at two widths, and walk costs and starting lengths under a sibling permutation. The permutation test fails when the walk uses the likelihood changes.

On the fitted inputs the first round's likelihood, candidates, chosen moves and gains match the original build on SARS-CoV-2 500, mpox 500, RSV 1000 and Ebola 362. In single multi-threaded runs, search time went from 2.5 to 2.6 s, 14.7 to 14.9 s, 9.1 to 10.1 s and 1.2 to 1.8 s. Ebola's first pass went from 67 to 93 ms, which is not yet profiled. The six-tip conflicting-insertion fixture again gives 16 candidates and a 43.938 gain with zero arms on.

Remaining work: [overlapping sources with different letters](../issues/M-sparse-gapped-ranges-expanded-into-sites.md) and [range keys for parsimony](../issues/M-sparse-insertion-walk-keys.md).
