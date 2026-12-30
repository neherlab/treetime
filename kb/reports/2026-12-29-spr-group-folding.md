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

