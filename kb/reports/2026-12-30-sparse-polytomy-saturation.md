# Work at polytomies and exact saturation in the SPR walk

This report covers 2026-12-30 at `8736b4ffd` plus experimental code in a separate worktree. It asks how much of the first SPR round is spent at polytomies, why that work is mostly wasted, and how much an exact saturation rule removes. It follows the [primitive cost report](2026-12-30-sparse-primitive-costs.md), whose per-operation breakdown did not separate work by node degree. All runs use the fitted trees in `.out/claude-night` (ebola_362, ncov_500, mpox_500, rsv_a_1000), one thread, the round harness in [test_rounds_data.rs](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_rounds_data.rs) and default search settings. Times are single runs.

## Where the walk spends its time

The test timer in [message.rs](../../packages/treetime/src/partition/marginal/sparse/message.rs) attributes every full product, narrow product, division and attachment of the walk to the node where it runs. The share of the timed walk work at nodes with eight or more children:

| Input | Nodes with 8+ children | Share of walk work there | Largest polytomy |
|---|---:|---:|---|
| mpox | 11 | 88% | 117 children, 76% of all timed work |
| SARS-CoV-2 | 14 | 71% | 33 children, 28% |
| Ebola | 8 | 64% | 28 children, 24% |
| RSV A | 5 | 8% | spread over binary and small nodes |

At a polytomy each walk that arrives does one full product and then one division and one attachment for each child edge. At the mpox 117-child node about 166 walks give 19,500 divisions and 19,400 attachments. The full product there has 117 operands and takes about 8 ms. RSV spends most of its search fitting lengths, which these timers do not cover.

The marginal pass behaves differently. Polytomies take 3–6% of the forward pass. Leaves take 38% (RSV) to 67% (mpox) of it, close to or below their share of the nodes (56% to 72%). A leaf costs about as much per call as a binary internal node, 1.7 against 1.9 ms on mpox, so the pass costs roughly the same per edge throughout.

## Sites where one arm disagrees

For each candidate site of a division at a node with eight or more arms, the walk recorded which arms of the full product carried their own explicit row there:

| | mpox | SARS-CoV-2 | Ebola |
|---|---:|---:|---:|
| Division candidate sites | 8.41 M | 442 K | 144 K |
| Only one arm differs and it is not the target | 96% | 91% | 93% |
| Kept explicit after the division | 0.36% | 2.2% | 0.7% |
| Only the divided target differs | 77 K | 23 K | 7.6 K |
| Kept explicit after the division | 0.3% | 0.8% | 0% |

The full product keeps such a site explicit because one dissenting row makes it differ from the default. Every division then evaluates it again, and almost always it folds back into the default.

[fold_saturated](../../packages/treetime/src/partition/marginal/sparse/placement.rs) already removes ranged tables of the full product whose winner is the default's and whose other states stay below `UNDERFLOW_GAP` (−750) after any target is divided out. Applying the same test to the explicit rows of the full product folds 84,931 rows on mpox. Division candidate sites at the large nodes drop from 8.41 M to 189 K, division time from 5.26 to 2.26 s and the search from 14.7 to 12.2 s. The explicit rows kept by each division are unchanged site for site, and the round outcome is identical. SARS-CoV-2 and Ebola fold nothing at −750.

Division time fell by the evaluation cost of the removed sites, about 250 ns each. The remaining 93 µs per division is the ranged part of the product, which this fold does not touch.

## Ranged tables of the full product

On mpox the full products create 1,056,641 ranged tables. Interning merges 674,404 of them as bitwise duplicates and the saturation fold removes 360,926. About 21,000 reach the divisions. Narrow products evaluate 840,763 groups and keep 28,014 tables. SARS-CoV-2 and Ebola intern about 1,500 and 1,900 tables and saturate none.

Classifying each table by the sum of ln(length) over the arms with data in it separates the outcomes sharply. Above −720 practically no mpox table saturates. Below −750 none is kept. The duplicates lie between −950 and −1,560, where the rows underflow to identical bits. −1,560 over about 117 arms is −13 per arm: most children of the polytomy have zero-length branches raised to the floor length. SARS-CoV-2 and Ebola never reach below −340.

The winning state of such a table is always the default's. A table's profile for state s sums log rows, so each arm adds its own term to every off-diagonal log ratio ln r_j − ln r_s. Short arms make it strongly negative. A long arm can make it positive but by at most its spread. The rule therefore holds whenever the summed terms stay below the cut-off, whatever the long arms do.

Folding saturated groups during evaluation, before tables are built, removed the tables but barely the time. Most of the cost is enumerating about 1,860 groups per 117-operand product and counting their letters.

## Clipping saturated ranges before the sweep

Dropping a whole arm table where it is saturated in every group it touches reduces the mpox full-product groups at large nodes from 1.05 M to 324 K. No arm's missing ranges qualify as a whole, because each contains some range where many arms lack data at once. Clipped per range, only the groups that are not saturated remain:

| Groups in full products at 8+ arm nodes | Now | Whole tables dropped | Clipped at 750 | Clipped at 150 |
|---|---:|---:|---:|---:|
| mpox | 1,048,838 | 324,042 | 16,547 | 10,489 |
| SARS-CoV-2 | 15,195 | 14,164 | 15,195 | 10,168 |
| Ebola | 9,462 | 9,462 | 9,462 | 7,083 |
| RSV A | 1,869 | 1,869 | 1,869 | 1,728 |

Narrow products behave alike: on mpox 807,850 groups become 11,163 at 750 and 6,891 at 150.

### The clipping pass

Before the group sweep of a full or narrow product, the experiment scores ranges from the messages. Each arm gets an upper bound on its off-diagonal term from its default rows, and each of its ranged tables and missing ranges changes that term by a deficit. A sweep over these boundaries sums the deficits. Ranges where the total stays below the bound are saturated. The bound is the cut-off minus the largest divisor spread for full products and the cut-off for narrow products. Saturated ranges are excluded from grouping and fall to the default rows.

A saturated group has the default's profile but not its log norm, which differs by the diagonal terms of the clipped arm rows. That difference is about the off-diagonal mass of an arm per site, multiplied by the number of sites. The pass therefore adds a correction: for each clipped piece of an arm table or missing range, its letter counts times the difference of the diagonal logs. This is one count per arm piece instead of one per group.

### Results

| | mpox, 750 no clip | mpox, clip 750 | mpox, clip 150 | SARS-CoV-2, 750 no clip | SARS-CoV-2, clip 150 |
|---|---:|---:|---:|---:|---:|
| Search | 13.2 s | 9.5 s | 7.3 s | 2.63 s | 2.04 s |
| Full products | 2.82 s | 1.23 s | 1.14 s | 0.13 s | 0.13 s |
| Narrow products | 2.50 s | 1.27 s | 1.19 s | 0.19 s | 0.18 s |
| Divisions | 2.30 s | 2.23 s | 1.34 s | 0.98 s | 0.49 s |
| Attachments | 2.70 s | 2.59 s | 1.67 s | 0.46 s | 0.42 s |
| Sites clipped | 0 | 65 M | 80 M | 0 | 8.4 M |

The explicit-row fold uses the same cut-off in each column. At 150 the full products hand fewer and sharper tables to divisions and attachments, and more explicit rows fold, so those phases also become cheaper. On SARS-CoV-2 the gain at 150 comes mostly from the explicit-row fold in divisions.

Candidates, accepted moves and the likelihood after the round match the unclipped run to six decimals on both inputs at both cut-offs. Individual candidate scores were not compared. With clipping at 750, 455 of 457 sparse, placement, regraft, rounds and topology tests pass. The two failures check that the post-evaluation fold finds saturated tables, which clipping now removes earlier. At 150 three more fail: two unit tests fix the gap at −750, and one builds a state that underflows the full product on purpose. No placement score differs from the dense oracle at either cut-off.

## Open points

- **Remaining product time.** Full and narrow products on mpox still take about 1.2 s each after clipping. Its parts are not yet separated.
- **Cut-off.** Terms below e^−150 changed no round outcome. A cut-off below −750 is an approximation and needs a scoring check before it becomes a default.
- **Caching.** The stored arms at a node do not change during a search, so the deficit coverage of the fixed arms could be computed once per node and round. A Fitch-pass heuristic from the number of children with data, together with their distances to data, could replace the message scores later.
- **SARS-CoV-2 and Ebola.** Their polytomy arms do not reach the exact bound, so most of their gain depends on the lower cut-off.

## How to reproduce

The experiment lives in a worktree of `8736b4ffd` and is switched on by environment variables in test builds: `SPR_EXPLICIT_GAP` folds explicit full-product rows at the given log gap, `SPR_CUT` sets the cut-off for all saturation tests, `SPR_CLIP` enables clipping, and `SPR_MEASURE` enables the per-group classification. The harness test is `measure_work_by_node_degree_on_data`, run as `SPR_DIR=.out/claude-night/<input> <test binary> measure_work_by_node_degree_on_data --ignored --nocapture`.
