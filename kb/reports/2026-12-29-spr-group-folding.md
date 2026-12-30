# Folding shared profiles during SPR search

Review of `3e03a8b68` on 2026-12-29. The question is how much work the search can avoid when many ranges of sites share a likelihood profile. The distinction that matters is between the log-space product at a wide node and the probability message sent on after leaving out a target.

## Where the work goes

The probe used the 500-tip [benchmark inputs](2026-12-29-spr-review.md#validation-and-inputs), seed 1, native parsimony followed by a JC69 fit without indels, and one search round on each fixed starting tree. As in `measure_rounds_on_data`, the tree and branch lengths were read back from Newick. Radius 10, slack zero, shortlist three, minimum gain 0.001. All SARS-CoV-2 prune edges were searched. To limit cost the mpox probe searched every eighth prune edge in graph order, starting with the first. This is a repeatable diagnostic sample, not an estimate of the whole-tree gain. Every target of each sampled prune was handled normally.

Counts below are cumulative over products, so a table used by 100 divisions appears 100 times in the work. They cover products built by the SPR walk only. They exclude initial propagation, row collection for fitting and the verification pass. Each table has four keyed rows on these inputs. A table can cover many intervals.

| Dataset and product | Products | Groups evaluated | Tables retained | Bit-identical duplicates among retained tables |
| --- | ---: | ---: | ---: | ---: |
| mpox, ordinary outside | 385 | 367,752 | 8,825 | 4,164 |
| mpox, full log product | 76 | 273,451 | 250,278 | 182,131 |
| mpox, divide out target | 2,539 | 20,441,307 | 25,513 | 10,415 |
| mpox, terminal score | 2,704 | 67,686 | 33,548 | 17,963 |
| SARS-CoV-2, ordinary outside | 3,406 | 111,874 | 55,422 | 22,721 |
| SARS-CoV-2, full log product | 726 | 56,528 | 29,832 | 14,859 |
| SARS-CoV-2, divide out target | 5,416 | 310,250 | 282,855 | 125,312 |
| SARS-CoV-2, terminal score | 6,465 | 347,698 | 94,003 | 57,705 |

For mpox, 97% of the nonterminal group evaluations came from target divisions. Just 0.12% of those groups survived. In one visit, the product over 117 arms kept 9,334 tables, including 6,859 duplicates. Successive divisions each evaluated about 9,335 groups and kept none. SARS-CoV-2 behaves differently. Around 91% of groups evaluated in divisions survived there.

## Why loosening the default comparison misses the main cost

[Walk::visit](../../packages/treetime/src/partition/marginal/sparse/placement.rs) forms one full product in log space when several targets are needed and there are at least four arms. It divides out each target in turn, emitting a probability message. Keeping the intermediate in log space protects rare states that can become important after division.

[Group construction](../../packages/treetime/src/partition/marginal/sparse/message.rs) collects ranges with the same input factors, subject to a memory budget. Different factors can yield exactly the same normalized table. The current comparison is only against the default. By that point the code has already split the ranges, counted states, constructed and normalized the rows. Folding then saves work in later consumers. At a terminal score the distribution is discarded immediately.

Of all the retained nonterminal tables, just 238 of 284,616 on mpox and 2,130 of 368,109 on SARS-CoV-2 would immediately pass the [proposed coarse test](../proposals/spr-staged-folding.md) against the default, applied to the same inputs. Only 29 of the 250,278 mpox log tables would pass. By contrast, 182,131 log tables repeat another table in the same product exactly, including the rows of unoccupied states. This is the opportunity to reduce the work **before** the target divisions.

## Where folding is safe

1. **Start with the temporary full log product.** After explicit sites have been handled, intern complete normalized tables within that product by their probability bits in canonical state order. Verify equality on hash collisions. Sum counts by state and unite sorted ranges, coalescing adjacent ones. Leave explicit sites and the accumulated likelihood untouched. Different inputs can have different normalizations even if their normalized rows are identical. Local groups can change the order of later reductions and which occupied rows are compared together, so verify downstream scores too.
2. **Test a stricter consumer-specific shortcut.** For a full log table used only for a single division per consumer, bound how much any denominator can change a pair of log odds. For positive finite divisor rows take the largest log maximum minus log minimum over all arms and rows, including explicit rows. Call this bound D. For each key require identical rows or the same single zero log entry in both the group and the default with all competing entries below −750 − D. After any one division the same entry wins and all other exponentials underflow in the current double-precision softmax. The winning entry gives the same normalization. Fall back on zeros, nonfinite values or an inconclusive bound. Keep the original normalization already accrued by the full product. This argument concerns the [current floating-point normalization](../../packages/treetime-utils/src/array/softmax_with_log_norm.rs) and one subsequent division only.
3. **Keep the stored forward layout intact.** [visit_shared_pairs](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs) takes the matching subtree group from the first range. [unobserved_log_lh](../../packages/treetime/src/partition/marginal/sparse/forward.rs) likewise tests missingness at the first range. Merging across either boundary can silently associate all counts with the wrong evidence. Sharing immutable row storage would be possible while retaining separate counts and range identities. Avoid a global change to the [folding rule](../decisions/sparse-fold-relative-tolerance.md).

> [!NOTE]
> Both folds of the temporary full product are implemented: exact interning (`3cf73a090`) and the saturation bound of point 2 (`9dc14c193`). An mpox_500 round went from 248 to 23.5 seconds of search with the same candidates and gains. See [the fixes of the review](2026-12-30-spr-review-fixes.md).

## Serial checks of the prototypes

The first parallel trials overlapped compilation and had substantial CPU contention. These measurements were repeated serially after the build finished. GNU time reported 99% CPU for every process. Each row is one observation, so small differences need replication. Times are for search alone. The mpox test still samples every eighth prune and the SARS-CoV-2 test searches every prune. The experiments used an isolated instrumented copy at `3e03a8b68`, before the later changes to fitting. Each variant below starts from the same fixed tree and uses only the indicated change.

| Variant | mpox search | mpox input tables across divisions | SARS-CoV-2 search | SARS-CoV-2 input tables across divisions |
| --- | ---: | ---: | ---: | ---: |
| Original | 34.9 s | 20,445,405 | 8.4 s | 319,221 |
| Intern identical log tables | 16.7 s | 5,499,408 | 7.2 s | 191,361 |
| Division bound alone | 6.8 s | 38,209 | 8.5 s | 319,221 |
| Relative 0.1 and absolute 0.1/L | 32.5 s | 20,251,325 | 7.8 s | 318,532 |

All four variants found the same above-threshold candidate IDs on each input. The largest predicted gain change from either structural optimization was 1.9e-8 on mpox and below the printed precision on SARS-CoV-2. The coarse tolerance changed gains by up to 0.000166 and 0.000116 respectively. These checks do not constrain the scores of rejected placements.

The division bound alone also completed a **full** first mpox round in 55.2 s of search, 3.1 s of application and 65.0 s of process wall time. It returned 12 candidates and accepted two moves. The predicted gain and gain from the standard verification pass both rounded to 3.919. There is no full original timing in this experiment from which to infer an end-to-end speedup. Local records are under `.out/bench-large/folding/{mpox,ncov}/serial*.log` and `mpox/full512.log`.

## Verification of the revised implementation

At `7ed97edeb`, the temporary product uses both optimizations. The [wide-node test](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_placement_dense.rs) now exercises a 160-tip star with gaps and unknown ranges under a nonuniform model and JC69 at two rates. It checks that each partition actually removes saturated tables. All 159 target scores for the chosen prune agree with ordinary division within 1e-9 and direct multiplication within 1e-8. This comparison uses exact folding elsewhere.

The [rare-state test](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_group_profiles.rs) starts with log probability −751, whose exponential rounds to zero. A divisor with log spread 48 prevents folding and division restores the alternative at log probability −703. The comparison therefore exercises a state that would be lost if the saturation decision ignored the divisor. This supports keeping the division-aware bound separate from an absolute tolerance on probability rows.

The release checks for sparse marginal inference, shared profile storage and optimizer SPR passed 326 tests with 9 ignored. The [original CLI fixtures](2026-12-29-spr-review.md#six-tip-reproduction) also confirmed the unary tree completes, the negative threshold is rejected and one iteration starts search at −430.318.

A separate serial run of `measure_rounds_on_data` at the revised implementation used the same two 500-tip trees, all prune edges, one round, one test thread and `RAYON_NUM_THREADS=1`. Both processes reported 99% CPU.

| Input | Search | Apply | Candidates | Accepted | Predicted gain | Realised gain |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| mpox | 45.4 s | 2.9 s | 12 | 2 | 3.919 | 3.919 |
| SARS-CoV-2 | 7.0 s | 0.29 s | 18 | 6 | 38.115 | 38.162 |

Both runs reproduce the corresponding full prototype candidate counts, accepted counts and realised gains to the precision printed. The mpox time is for the first round on this tree. The [separate multi-round measurement](2026-12-30-spr-review-fixes.md#the-folds-of-the-full-product) reports 23.5 s per round across a refinement. Keep first-round and average timings separate.
