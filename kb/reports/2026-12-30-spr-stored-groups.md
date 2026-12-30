# Where the stored sparse groups sit

> [!IMPORTANT]
> These counts come from the round harness before it filled terminal gaps as the command line does by default. Terminal gap runs then became explicit rows. The [locality report](2026-12-30-sparse-message-locality.md) repeats the censuses with the fill.

I counted the nondefault ranged tables in both directions of every edge after a fresh JC69 marginal pass on the fitted seed 1 trees from the [500-tip benchmarks](2026-12-30-spr-benchmark-rerun.md). One group can cover many disjoint intervals. The counts exclude the default table of each message, explicit site rows, node posteriors and the temporary products built during a search. The [earlier search counters](2026-12-30-spr-review-fixes.md) count work across many visits.

## Why groups exist

A table maps each canonical sequence letter to a normalized likelihood vector and a multiplicity. At two sites with Fitch letter A, imagine two equally distant children. With symmetric transitions let p be the probability of staying A and q the probability of changing from C to A. Two observed As give odds (p/q)² for A versus C. One A and one missing call give p/q. The letter alone cannot recover the strength of evidence.

[Group construction](../../packages/treetime/src/partition/marginal/sparse/message.rs#L443) partitions ranges by the selected input of each factor (default, numbered table or missing). Identical selections can reuse a group across disjoint ranges. Different selections can yield identical numerical results. The [product](../../packages/treetime/src/partition/marginal/sparse/message.rs#L230) compares each occupied row with the default row for its letter. A single failing component keeps the whole table, including unoccupied rows. The actual normalization enters the total likelihood even when the row folds. The persistent product does no general comparison with earlier nondefault tables.

* **Up, child to parent.** A leaf needs no ranged tables. Internal nodes omit positions missing throughout the subtree. Partial missingness or a nondefault input can change the product in the remaining positions.
* **Down, parent to child.** The product uses the parent side and siblings. The [child layout](../../packages/treetime/src/partition/marginal/sparse/forward.rs#L260) also splits ranges even though the child's evidence is excluded. Where the child has no data the product forces a group to survive. Where the parent already has no data the child inherits outside rows. Listing explicit child sites afterwards can further reduce counts.

[Edge pairing](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs#L91) reads just the first position of a downward group. It either skips all its sites or pairs all its counts with one upward table. The default has separate residual-count logic covering multiple observed partners. Missing sites must stay out of those counts. They contribute no branch-length information, but [their outside likelihood](../../packages/treetime/src/partition/marginal/sparse/forward.rs#L445) still includes count × log(π · outside). Descendants may also need the outside rows. A separate count and range mapping can refer to the same probability vector as another group.

## Historical baseline at a8effe3ed

The ignored test `measure_table_merging_on_data` gives the counts below. A separate diagnostic in a local source copy examined every stored table after the pass, using the same `tests::load` helper. For each table it classified the first range by child coverage and partner, compared positive-count rows with that message's default, and recorded all four vectors by float bits. The historical probability fold required both absolute difference ≤ 1e−9 and absolute log ratio ≤ 1e−3, with zeros matching zeros.

| 500 tips | Up | Down, child observed | Down, child missing | Down share | Down to leaf |
|---|---:|---:|---:|---:|---:|
| SARS-CoV-2 | 1,420 | 15,639 | 5,834 | 93.8% | 16,725 |
| mpox | 3,184 | 20,588 | 59,827 | 96.2% | 68,197 |

The leaf column is a subset of both downward categories combined. The same skew appears for intervals. SARS-CoV-2 has 4,375 up and 44,144 down. Mpox has 33,095 up and 239,988 down.

| Data and direction | Empty after listing | Nonempty matching both limits | Fails only relative limit | Fails absolute limit |
|---|---:|---:|---:|---:|
| SARS-CoV-2 up | 0 | 0 | 997 | 423 |
| SARS-CoV-2 down observed | 6 | 0 | 14,482 | 1,151 |
| SARS-CoV-2 down missing | 619 | 1,130 | 2,070 | 2,015 |
| mpox up | 0 | 0 | 2,562 | 622 |
| mpox down observed | 3 | 0 | 17,881 | 2,704 |
| mpox down missing | 612 | 42,584 | 6,891 | 9,740 |

Of the nonempty downward missing groups, 564 on SARS-CoV-2 and 41,186 on mpox match the default exactly on occupied rows. An empty group has zero shared multiplicity at inspection time. Its ranges may still participate in lookups, so this count alone does not justify deletion.

Requiring bit-identical vectors on all four rows and grouping only within one message, one coverage class and one child partner gives 3,701 distinct sets of vectors among 5,834 SARS-CoV-2 downward missing tables and 7,865 among 59,827 mpox tables. Counts and ranges would still have to be preserved. This estimates duplication, without measuring memory or runtime.

## Revised tolerance committed in 75e9a6d83

I repeated the pass with the revised probability tolerance of 1e−8 and exact zero matching. Log products retain the 1e−3 log ratio check. The change affects inputs to subsequent products, so the new counts cannot be obtained simply by filtering the earlier tables.

| 500 tips | Up | Down, child observed | Down, child missing | Down share | Down to leaf |
|---|---:|---:|---:|---:|---:|
| SARS-CoV-2 | 277 | 311 | 3,465 | 93.2% | 3,134 |
| mpox | 320 | 485 | 29,932 | 99.0% | 27,958 |

| Down, child missing | Empty | Exactly default on occupied rows | Within tolerance only | Outside tolerance | Distinct full vector sets within messages |
|---|---:|---:|---:|---:|---:|
| SARS-CoV-2 | 259 | 256 | 1,419 | 1,531 | 3,381 |
| mpox | 291 | 22,259 | 2,419 | 4,963 | 5,112 |

Every mpox missing table outside tolerance has at least one occupied component differing by more than 1e−6. The mpox missing tables cover 84,700 intervals, of which the count of tables alone gives little indication. For observed downward tables and upward tables there are no bit-identical full duplicates within the same message and partner under the new tolerance.

## Proposed follow-up

The [downward table proposal](../proposals/sparse-downward-tables.md) targets fragmentation during construction. The leaf column above includes both observed and missing tables. Of the missing tables alone, 27,668 on mpox and 2,943 on SARS-CoV-2 point to leaves. This leaves 2,264 and 522 respectively in messages into internal nodes. Expect the main benefits in storage and the forward pass.

## Distance from the last ancestor with data

I traced each downward missing table in the revised census up the tree until the parent had data at its first position. At each step I checked that the entire list of ranges matched the table on the incoming edge. All checks passed. Neither tree had a table missing through the root. A root without data would require the separate uniform case.

The downward message is stored at the parent end of its edge. A newly missing range therefore has zero propagation distance. For inherited tables I summed the effective forward branch lengths from the boundary parent to the current parent, excluding the receiving edge. I applied the transposed transition matrix once to each original row, normalized it and compared every component with the stored row. The maximum absolute error was 3.11e−15 for mpox and 2.45e−15 for SARS-CoV-2 (rounded up). This tests profile values under JC69, without testing the accumulated scalar normalization or SPR scores.

| Downward missing tables | mpox | SARS-CoV-2 |
|---|---:|---:|
| Newly missing at this edge | 24,689 | 1,693 |
| Inherited from above | 5,243 | 1,772 |
| Nonempty inherited tables differing from the local default | 4,963 of 4,963 | 1,515 of 1,515 |
| Newly missing tables outside the local default tolerance | 0 | 16 |
| Distinct (receiving edge, distance) pairs | 2,125 | 1,540 |
| Distinct (receiving edge, distance, exact four-row values) | 5,112 | 3,381 |
| Representatives at the probability tolerance | 2,125 | 2,026 |

For the last row I grouped within each edge and distance, took tables in decreasing order of site count and added a representative whenever no earlier representative matched all sixteen components at 1e−8 with zeros matching only zeros. This includes empty tables and unoccupied rows. The result estimates the cost of sharing the numerical values while keeping counts and mappings separately. It is a greedy count, not an optimum or a timing measurement. Excluding zero-count tables gives 1,835 and 1,767 representatives respectively.

**Mpox.** Node 697 alone produced 21,916 newly missing tables on 115 child edges, all with one bit-identical set of four vectors. Edge 611 alone held 1,509 such tables covering 1,997 intervals. The largest component spread within any edge and distance across the tree was 1.53e−9. Most duplication originates where the data disappear. Deferring propagation alone would leave 82% of the tables in place.

**SARS-CoV-2.** Within one edge and distance the maximum spread was 3.16e−4. Even with all four rows occupied, tables 0 and 2 on edge 385 differ by 4.52e−8 at zero distance. No single vector can be within 1e−8 of both. Four exceptional source tables account for 475 inherited tables. Grouping the ordinary cases by edge and distance and keeping each exceptional source table separate within each receiving edge gives 2,027 groups. The largest within-group component spread among ordinary cases was 9.42e−9.

### Implementation implications

The [revised proposal](../proposals/sparse-downward-tables.md) combines identical missing ranges while constructing the output, then propagates eagerly. Retain distinct exceptional boundary profiles. Deferred propagation is an open investigation.

### Are the 16 SARS-CoV-2 exceptions explicit at the boundary?

I checked all 754 site occurrences across the 16 source tables. All were covered by ranged tables in the last informative node's posterior. None was explicit there or in the downward message into the missing subtree. Counts here include the same position on multiple edges.

| Input pattern at that node | Source tables | Site occurrences |
|---|---:|---:|
| Another child also missing | 10 | 230 |
| Ranged input from above | 3 | 262 |
| Ranged input from a sibling | 3 | 262 |

Of the 230 occurrences with another child missing, 84 were explicit in the incoming message from above. Those folded into the shared output at the node. No sibling message had an explicit row or sibling edge a Fitch substitution at these positions.

The existing explicit-row path in MissingRows::within and inherited_rows can carry short exceptions. Use the normalized outside row keyed by the boundary reference letter, remove the corresponding shared multiplicity and retain the original normalization. Leave the Fitch missing mask unchanged. A posterior row includes the prior and cannot be copied directly as an outside likelihood.

The two single-site and four three-site sources account for 479 stored tables including descendants. Expanding them would require 1,433 explicit row occurrences. Expanding all 16 would replace 491 tables with 2,227 rows, including two 258-site runs. These are representation counts only. Compare memory and search cost before choosing a cutoff.

## Storage and pass timing after review

A release diagnostic on a local copy of the sparse code with the `75e9a6d83` rule repeated the same JC69 fixture three times per dataset with one Rayon thread. Counts were stable. Timings below are medians from the final marginal pass of each invocation. The harness also runs an initial pass when loading the data. These measurements precede any change to the builder.

| Downward missing storage | Mpox | SARS-CoV-2 |
|---|---:|---:|
| Leaf table slots and index entries | 9.33 MiB | 0.94 MiB |
| Internal table slots and index entries | 0.83 MiB | 0.16 MiB |
| Shared interval payload, counted once | 0.94 MiB | 0.06 MiB |
| Total live payload | 11.10 MiB | 1.17 MiB |
| Unused capacity in all downward table vectors, separate | 9,152 slots | 11 slots |

On this build `size_of::<SharedTable>()` was 288 bytes with four inline nucleotide rows. Each interval contributes 24 bytes to the message index. Count the 16-byte start/end pairs once per distinct backing slice because inherited tables share them. The census found 61,463 distinct interval entries on mpox and 4,258 on SARS-CoV-2. Shared payload is reported separately because a slice may serve both leaf and internal messages. Excludes Arc headers, allocator overhead, temporary storage and spare capacity. These figures measure the contents of retained allocations. They do not estimate peak RSS saved. In particular, merging does not eliminate all intervals.

| Median time | Mpox | SARS-CoV-2 |
|---|---:|---:|
| Build all messages into leaves | 958 ms | 41 ms |
| Build all messages into internal nodes | 470 ms | 19 ms |
| Entire marginal pass, rounded by harness | 2.0 s | 126 ms |

For node 697 on mpox the median time in the 117 outgoing `msg_to_child` calls was 1.041 s (0.937–1.066 s). Preparing the shared parent inputs took another 24 ms. This overlaps the leaf and internal totals above. These timers include observed and missing regions, all products, site listing and assembly. They do not isolate allocation time or establish a possible speedup. In particular, the builder still pays to evaluate each product.

| Newly missing tables compared to outgoing default on all four rows | Mpox | SARS-CoV-2 |
|---|---:|---:|
| Total | 24,689 | 1,693 |
| Bit-identical | 22,267 | 256 |
| Within the probability tolerance, including exact | 24,689 | 1,677 |

All 21,916 newly missing tables at node 697 matched their respective outgoing defaults exactly. Accumulating only those exact matches once per affected message replaces 21,916 slots with 115 and avoids 5.99 MiB of live table slots at that node alone on this fixture. This projection excludes capacity effects, interval storage and any downstream changes. The tolerance totals agree with the occupied-row check on these data. They do not settle whether arbitrary zero-count rows can safely be ignored elsewhere.
