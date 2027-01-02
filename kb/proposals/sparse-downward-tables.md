# Fewer ranged tables in sparse downward messages

> [!NOTE]
> Stages 1 and 2 have been superseded by [general product sharing and indexed intersections](sparse-profile-simplification.md). Default-equivalent ranges can now disappear without a separate missing-default table. The remaining question is [deferred propagation](../issues/N-sparse-inherited-profile-distance.md).

Proposal, 2026-12-30. Based on the [stored group measurements](../reports/2026-12-30-spr-stored-groups.md) with the probability fold now in `75e9a6d83`. No change to the scientific model, fold thresholds or CLI is proposed.

**Goal. Keep the stored representation compact during the forward pass.** A thousand identical tables on a single edge should become one table with a thousand intervals or fewer. This is worthwhile for predictable storage and simpler downstream traversal even if search time stays flat. Aim for a small change to the existing builder. Avoid a second materialization pass or a permanent hash map. Check for regressions in construction cost.

The primary targets are retained bytes, allocation traffic and pass work after the output is built. The construction still enumerates the original input groups. [Avoiding repeated enumeration during SPR](sparse-fold-missing-factors.md) is a separate problem. Use a single builder for exact matches and any later experiment with the existing probability tolerance. Keep exact and approximate results independently testable. Defer lazy propagation.

Keep ranges as ranges, including single-position ranges. Keep explicit site profiles for site-specific evidence. A range says where a pattern of evidence applies. The same probability vectors can serve many such ranges.

## What we would save

One table contains a row per reference letter, counts by letter and a list of intervals. Counts below are stored nondefault tables after a marginal pass on fitted 500-tip trees, seed 1, JC69. They exclude explicit sites, default tables, posterior tables and temporary SPR products.

| Location or alternative representation | Mpox | SARS-CoV-2 |
|---|---:|---:|
| Upward | 320 | 277 |
| Downward with evidence below | 485 | 311 |
| Downward without evidence below | 29,932 | 3,465 |
| Of these, newly missing on this edge | 24,689 | 1,693 |
| Of these, inherited through a missing parent | 5,243 | 1,772 |
| Distinct exact four-row sets within each missing part of a message | 5,112 | 3,381 |
| Distinct receiving edge and distance pairs | 2,125 | 1,540 |
| Representatives within tolerance by edge and distance, including exceptions | 2,125 | 2,026 |

| Missing tables by receiving node | Mpox | SARS-CoV-2 |
|---|---:|---:|
| Into leaves | 27,668 | 2,943 |
| Into internal nodes | 2,264 | 522 |

The broader leaf counts of 27,958 and 3,134 include observed tables. In [Walk::visit](../../packages/treetime/src/partition/marginal/sparse/placement.rs), a walk arriving at a leaf has no remaining target and returns before constructing arms. A downward step towards a leaf uses its upward message. The fitted downward message is accessed by an upward step from an internal node. Thus only the internal subset is directly relevant to these reads during search. A flat search time is consistent with success. Measure forward construction, posterior processing and storage separately.

The [storage and timing census](../reports/2026-12-30-spr-stored-groups.md#storage-and-pass-timing-after-review) measured 11.10 MiB of live missing-table and range payload on mpox and 1.17 MiB on SARS-CoV-2. Across three single-threaded runs the median time to build all outgoing messages at mpox node 697 was 1.041 s. This includes product evaluation that merging leaves in place. No speedup has been measured.

The last three rows of the first table describe alternative censuses of the same missing tables. They are neither additive nor predicted runtime savings. The exact count includes inherited tables. The tolerance count uses a greedy comparison of all four rows within each edge and distance. An implementation that preserves every distinct exceptional source can keep more.

On mpox, node 697 produced 21,916 newly missing tables across 115 child edges with bit-identical vectors. Edge 611 alone had 1,509 tables covering 1,997 intervals. Combining identical new tables within each of these 115 messages would leave 115 tables at that node. All matched the outgoing default exactly. This eliminates 5.99 MiB of occupied table slots in the projection without a cross-edge dictionary. On SARS-CoV-2, exact sharing alone has much less potential.

## What has to remain distinguishable

For a directed edge from parent p to child c, let M(c) be the sites with no evidence below c in this partition. Use `backward.child_no_data` from the [backward pass](../../packages/treetime/src/partition/marginal/sparse/backward.rs). A Fitch gap at an internal node can have observations below it. The node's `non_char` mask and M(c) serve different purposes.

| Sites | Meaning of the outside row | Storage rule |
|---|---|---|
| Outside M(c) | Paired with evidence below c | Leave existing pairing and folding unchanged |
| M(c) minus M(p) | Last informative ancestor is p | Combine disjoint ranges with the same boundary profile |
| M(p) | Parent also lacks evidence | Carry the boundary profile along the missing path, preserving exceptions |
| Missing through a partition root | No informative ancestor | Keep the existing uniform root case and reference counts |
| Explicit position inside any range | Site-specific row takes precedence | Exclude it from shared multiplicities and preserve the explicit lookup |

At a newly missing site the child's likelihood factor is one. The outside product there equals the full incoming product at p before applying the prior. Other children may also lack data or supply exceptional rows. Consequently this product can differ from the default for the outgoing message. A node posterior contains the prior and cannot be substituted directly.

[Group construction](../../packages/treetime/src/partition/marginal/sparse/message.rs) splits ranges by input factors. The [forward layout](../../packages/treetime/src/partition/marginal/sparse/vertex.rs) also splits by the excluded child's tables and missing mask. Different selections often normalize to identical rows. Today `spec.keep` forces missing groups to survive even when they match the default. Keep the coverage guarantee while reducing the number of tables representing it.

### Why ordinary default counts cannot absorb missing sites

[Edge pairing](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs) inspects the first position of each outside table. It skips a wholly missing table or pairs its counts with one child table. Ordinary default counts participate in residual pairing across observed child groups. Mixing missing and observed counts would silently assign branch-length dependence to missing sites.

[MissingRows::within](../../packages/treetime/src/partition/storage/sparse.rs) also assumes complete coverage of missing positions by ranged and explicit rows. A merged missing table may use the same vectors as the ordinary default while owning separate ranges and counts. This leaves both consumers intact. There is no need for a second permanent copy of the Fitch missing mask.

## Stage 1. Merge exact copies at the boundary

> [!NOTE]
> Implemented on 2026-12-30 in `combine_messages`. A forced missing spec whose rows all equal the outgoing default bit for bit joins one missing table per message. `test_merging_missing_tables_changes_no_row_count_or_likelihood` compares the merged and unmerged passes, including an explicit site inside a merged range. `measure_missing_merge_on_data` (one thread, the fitted seed 1 trees) gave these results:
>
> | Downward ranged tables | Mpox before | Mpox after | SARS-CoV-2 before | SARS-CoV-2 after |
> | --- | ---: | ---: | ---: | ---: |
> | Into leaves | 39,975 | 8,932 | 8,002 | 7,992 |
> | Into internal nodes | 5,206 | 2,583 | 2,146 | 2,146 |
> | Intervals | 114,361 | 74,422 | 15,251 | 15,251 |
> | Retained (tables, range index, distinct interval allocations) | 16.9 MiB | 5.8 MiB | 3.4 MiB | 3.4 MiB |
>
> These counts fill terminal gaps as the command line does by default. The first version of this note used the round harness before it applied the fill, which listed terminal gap runs as explicit rows. See the [locality report](../reports/2026-12-30-sparse-message-locality.md). Likelihoods are unchanged. Single-thread SPR searches from the command line, which always filled terminal gaps, made the same moves with the same final likelihoods: search 112 s against 115 s on mpox and 25 s against 26 s on SARS-CoV-2, within noise. Peak memory stayed at 172 MB on mpox. Almost no SARS-CoV-2 table matches the default on all four rows bit for bit, so any gain there needs stage 2.


Implement directly in the ranged output loop of [combine_messages](../../packages/treetime/src/partition/marginal/sparse/message.rs). Enable the accumulator only for a downward product with the excluded child's layout. [msg_to_child](../../packages/treetime/src/partition/marginal/sparse/forward.rs) appends inherited rows later. Do not apply this to ordinary retained groups, log products, or temporary SPR products.

1. Compute each spec's normalized rows, counts and contribution to the likelihood as today. Keep the original deductions from the default counts. Only the destination of the retained output changes.
2. For a forced missing spec, compare every ordered state label and component bit for bit against the outgoing default vectors, including zero-count rows. Accumulate matches in one missing table per message with its own counts and ranges. Store the vectors once. Keep unforced groups on their existing path.
3. For mismatches, retain distinct ranged tables. The simplest first patch ends here. If duplicate exceptions remain appreciable, combine them by the same full key within this message. Try a direct comparison with the first exception before allocating any lookup structure. Use the key semantics of [RangedTables::interned](../../packages/treetime/src/partition/storage/sparse.rs). If many keys occur, avoid a quadratic scan. No approximate matching between exceptions.
4. Sum per-state counts and append the original intervals to each destination. Sort and join adjacent intervals within a destination, leaving observed holes intact. Build the range index once before explicit candidate resolution. Preserve deterministic order and coverage even for zero shared counts. Assert that every merged range lies in M(c) minus M(p).
5. Exact equality ensures a candidate finds the same row during explicit site processing. Let it contribute its own normalization and update the destination count exactly once if it folds. Keep explicit overrides and subsequent child site listing unchanged. Inherited rows continue to propagate eagerly from the compact boundary tables.

Post-construction interning is useful as a diagnostic oracle only. It pays the allocation cost before discovering duplicates.

For example, two newly missing intervals with the same vectors and shared counts (7,2,0,1) and (0,3,1,0) become one table with counts (7,5,1,1). An observed interval between them remains untouched. An explicit site already excluded from either count remains explicit.

## Stage 2. Share the boundary default and retain exceptional ranges

The historical census below predates indexed intersections.

Compare each newly missing table directly with the fixed default of its own outgoing message. A match joins one missing table using those default vectors and separate multiplicities. An exception remains a ranged table and can still share with an identical exception. The table persists even if it covers one nucleotide. No range is expanded into explicit sites.

This is an optional comparison mode in the same builder, with a separate accuracy decision. Use the [current probability rule](../decisions/sparse-fold-relative-tolerance.md) from `75e9a6d83`: absolute difference at most 1e−8, zero matching only zero. Log products additionally require the 1e−3 log ratio limit and are outside this change. Test all keyed rows first. The census of occupied rows is an optimistic estimate. Do not chain approximate matches.

Replacing a near match before candidate processing can change whether a candidate folds. Preserve the original comparison for candidates overlapping a proposed approximate merge, and check the final representative directly as well. A conservative first variant keeps such specs on the exact path. Never turn an exceptional range into explicit sites. Use the product's counts and original state keys under deletions. Use range counts from the state walk as a test oracle.

> [!NOTE]
> After stage 1, approximate merging could fold 3,921 newly missing SARS-CoV-2 tables and 3,741 mpox tables, about 1.1 MiB each. Another 258 and 935 differ beyond the tolerance. No table passes on occupied rows alone, so all rows can be compared. The counts fill terminal gaps. These estimates describe the earlier aligned layout.

On mpox 22,267 of 24,689 newly missing tables matched the default bit for bit. All 24,689 matched within tolerance on all four rows. On SARS-CoV-2, 256 matched exactly and 16 of 1,693 failed even at tolerance. Ten involved another missing child, three a ranged input from above and three a ranged sibling input. All covered genuine ranges at the last informative ancestor. Even at zero distance two tables with all four rows occupied differed by 4.52e−8. Distance alone cannot identify them.

> [!NOTE]
> The [locality report](../reports/2026-12-30-sparse-message-locality.md#where-the-downward-tables-are) found that newly missing tables are also read in every SPR walk product and are the sources of all inherited ranges. Their value lies in search work as well as storage. `PathStates` can count their ranges on demand, so a count vector on the default's rows needs no stored table.

| Downward table class | SARS-CoV-2 | Mpox |
| --- | ---: | ---: |
| Newly missing, already merged | 253 | 459 |
| Newly missing, within `1e-8` of the default on all four rows | 3,814 | 3,663 |
| The same, containing an explicit site | 107 | 78 |
| Newly missing, within tolerance on occupied rows only | 0 | 0 |
| Newly missing, outside tolerance | 258 | 935 |
| Inherited, all differing from the receiving default | 4,913 | 4,581 |
| Observed | 793 | 1,799 |

## Stage 3. Evaluate deferred propagation of inherited ranges

Deferred. Outside the proposed builder change. Revisit only if the eager implementation still spends appreciable resources on inherited ranges.

> [!NOTE]
> After stage 1, inherited tables are the largest class in downward messages into internal nodes: 915 on SARS-CoV-2 and 953 on mpox, against 479 and 805 observed tables. Every SPR walk product evaluates them, although groups with one operand with data take a modest share of search time. The [locality report](../reports/2026-12-30-sparse-message-locality.md#inherited-rows-and-their-source) also shows that the closed form serves placement. A subtree attached in a missing clade sees T(d + pendant) applied to the boundary row, with an analytic derivative along the edge. The [walk measurement](../reports/2026-12-30-sparse-message-locality.md#walk-products) gives that work.

[Investigation](../issues/N-sparse-inherited-profile-distance.md)

At a missing boundary retain the source row set and its interval mapping. The downward message on p → c is stored at p. Its distance is zero for newly missing ranges. To construct the message from c to a grandchild, add the effective length of p → c exactly once. Use the lengths after the same floor and scaling as the forward pass. Do not include the outgoing edge to the grandchild.

Under a fixed transition model the inherited normalized likelihood vector at distance d is

\[
    u(d) = P(d)^T u(0), \qquad q(d) = u(d) / \sum_i u_i(d).
\]

This uses the code's transition convention. A direct application reproduced all inherited rows within 3.2 × 10⁻¹⁵ on the two JC69 trees. The source includes the actual exceptional profile when present. In the measurements every nonempty inherited table differed from its receiving message's default.

First measure the cost after stages 1 and 2. Eager propagation of the fewer tables may already suffice. If needed, keep immutable sources in the fitted pass and resolve a row set once per source and effective distance per model, partition and rate category. Keep counts and ranges local to the message. Use exact distances without binning. When the model changes along the path, materialize at the change or use the existing stepwise path. Scope references to a fitted snapshot. A rejected SPR trial must leave it unchanged. Rebuild affected sources and distances on an accepted topology change or refit, with a full refresh as the initial safe fallback.

A lazy implementation still needs the scalar likelihood contribution during the pass. If calculating it requires materializing every row, compare eager computation followed by release against caching. Do not add a cache without measuring its lifetime and reuse.

## Likelihood accounting and SPR

- In [combine_messages](../../packages/treetime/src/partition/marginal/sparse/message.rs) retain every original count times log normalization before sharing. Equal normalized vectors can have different input scales. Keep the per-site contribution of explicit candidates. Changing the order of later sums can introduce roundoff.
- In [unobserved_log_lh](../../packages/treetime/src/partition/marginal/sparse/forward.rs) retain the sum of count × log(π · q) and the corresponding explicit terms. With nonuniform frequencies this depends on the row. The inherited normalization accumulated over a path must equal the log of the cumulative normalization for a normalized source. Charge only the increment since the previous message if it already contains earlier terms. Preserve the root's initial scale separately.
- A missing range gives no information about the receiving branch length. In [SPR placement](../../packages/treetime/src/partition/marginal/sparse/placement.rs) a newly attached subtree can supply evidence there. Resolve the outside row by position and inherited reference state, including through deletions, before combining the arms. A scalar alone cannot serve that lookup.
- Keep log-space products used before division under their current rules. This proposal changes stored probability tables. The [earlier proposal on missing factors](sparse-fold-missing-factors.md) concerns the work of generating products and their normalization terms.

## Verification and stopping criteria

**Exact change.** Use one synthetic multifurcation with disjoint and adjacent missing ranges, an observed hole, an explicit site inside a range, zero-count rows and nonuniform frequencies. Check counts, coverage, scalar totals and bit-identical row lookups. Run existing dense and SPR oracles, the census and a one-thread timing. Success means less fragmentation with unchanged numerical behavior apart from explained summation roundoff and no material regression. A minimum percentage speedup is unnecessary.

**Additional checks for approximate folding or deferred propagation.** Keep the original path available as a test oracle.

1. Construct small trees with disjoint and adjacent missing ranges, explicit positions inside them, a long deletion, a resolved internal gap with observed descendants, and an entirely missing root range. Include multifurcations, unequal frequencies, zero-length input edges, distinct partitions and mixed rates.
2. Compare coverage, per-letter totals, explicit rows, resolved profiles by position, edge likelihoods at several lengths, node likelihoods and posterior rows. Verify that no table straddles missing and observed positions. For exact merging require the same stored probabilities and explain any aggregate differences by summation order.
3. Score every candidate on small trees, including a prune bringing data into an ancestral deletion and a parsimony tie. Compare fitted gains, ranking, accepted and rejected batches and a fresh reconstruction after acceptance. Test repeated searches after a branch or model refit. For approximate sharing record worst errors against both the original fold and dense results. A component tolerance gives no general bound on log-likelihood error.
4. Repeat the [seed 1 census](../reports/2026-12-30-spr-stored-groups.md) with the same fitted trees and one thread. Record boundary and inherited tables, intervals, explicit rows, unique vector sets, allocated bytes, peak RSS, pass time, search time and total optimization time. Include SARS-CoV-2, mpox and smaller Ebola and RSV controls. Compare identical inputs and settings with `-j 1`, using five-minute initial limits and reporting incomplete rounds separately.
5. Stage 1 should collapse the 1,509 identical tables on edge 611 into one on the original fixture. Use a synthetic equivalent for regression tests because edge numbers can change. Report the observed counts for stage 2 separately from the estimates above. Require additional evidence of benefit before adopting approximation or lazy propagation. [Earlier merging experiments](../reports/2026-12-30-spr-review-fixes.md#hashed-merging) illustrate why fewer tables alone cannot establish a speedup.
