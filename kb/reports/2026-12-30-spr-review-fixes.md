# Fixes of the SPR review and the cost of the search after them

On 2026-12-30, on `sparse-spr` after `2d77ab782`. This report follows the [review of SPR in optimize](2026-12-29-spr-review.md), its [group-folding report](2026-12-29-spr-group-folding.md) and the [fold-tolerance report](2026-12-29-fold-tolerance-spr.md). It records what each fix changed, and then experiments on folding and merging that are not committed.

## Setup

- **Data:**
  - ebola_362 and rsv_a_1000, the trees of the [rounds report](2026-12-29-spr-rounds.md);
  - ncov_500 and mpox_500, native parsimony trees with a jc69 fit, seed 1.
- **Runs:** `treetime optimize --spr --no-indels --model jc69 --representation sparse --tolerance 0.01 -j 1 --no-collapse-short-branches --no-merge-shared-mutations --no-hoist-reversions`.
- **Search:** the sum over rounds and cycles of the search time from `-v -v`.
- **Peak memory:** `/usr/bin/time -v`.

## Issues

| Issue | Commit | Outcome |
| --- | --- | --- |
| Handle unary parents | `8e7cce30e` | An edge that is the only child of its parent is never pruned. A test covers an internal unary node, a chain of two and a unary root. |
| Require realised gain | `0602a2931` | A batch is accepted only when its realised gain is finite and positive. A negative or non-finite `spr.min_gain` is refused as an invalid parameter. |
| Evaluate the last fit | `46bf53fda` | When the iteration limit stops a fit, it is evaluated once more before the search starts. |
| Release rejected trials | `4c945f9f3` | Trials are seeded from the stored messages without cloning edges, and the previous trial is dropped before a retry. Peak memory on rsv_a_1000 fell from 163 to 158 MB. |
| Poll cancellation, report progress | `d48848fec` | Cancellation is checked before each prune and each move of a batch. Progress is logged every 10 seconds in a round. |
| Reuse shortlist messages | `7c9ff0512` | Fitted places are scored on their rows instead of a fourth walk. A walk at the fitted lengths remains as a test oracle. |
| Audit distinct attachments | `bde904aed` | Measured, heuristic kept. Filling three distinct places changed no gain on ebola_362 or rsv_a_1000, and 0.001 on ncov_500, for 10 % to 50 % more search. |
| Fold before division | `3cf73a090`, `9dc14c193`, `2d77ab782` | Exact interning, then the saturation bound. See [the folds of the full product](#the-folds-of-the-full-product). Verification with indels and mixed rates [remains open](../issues/M-spr-fold-before-division.md). |
| Reduce late-round scans | — | Measured, [still open](../issues/M-spr-late-round-search.md). A local-first policy needs an end-to-end test. |

## The folds of the full product

At a node with at least four arms, `Walk::visit` forms the full log-space product once and divides each target out of it. Two folds of that temporary product are committed:

1. **Interning** (`3cf73a090`): tables with identical rows are merged, with counts summed and ranges united.
2. **Saturation** (`9dc14c193`): a table is folded into the default when each row is saturated. A row is saturated when its winner is exactly 0 and every other entry is below −750 − D. D is the largest log spread of any divisor row. After any single division, such a row gives the same one-hot row and normalization as the default, bit for bit.

The tests compare every score with the plain division and with no division. The bound is tested on its edges and with a zero divisor.

Search time, summed over each run:

| Step | ebola_362 | rsv_a_1000 | ncov_500 | mpox_500 per round |
| --- | ---: | ---: | ---: | ---: |
| At `3e03a8b68` | 17.0 s | 56.3 s | 74.7 s | 248 s |
| Rows scoring (`7c9ff0512`) | 15.5 s | 51.8 s | 68.8 s | 240 s |
| Interning (`3cf73a090`) | 11.6 s | 51.3 s | 57.0 s | 105 s |
| Saturation (`9dc14c193`) | 12.6 s | 49.6 s | 53.8 s | 23.5 s |

Moves and likelihoods are unchanged. The whole mpox_500 refinement now finishes in 4 min 44 s. Before, its first round alone took four minutes. On ebola_362 the saturation step is within run-to-run noise.

## Folding and merging on absolute tolerance

These experiments ran on an uncommitted build with environment switches. The switches were:

- **abs:** the relative limit off and an absolute limit of `1e-8`, for every fold, including the log-space products;
- **abslog:** the same for probability rows, but log-space products keep the relative limit `1e-3`;
- **groups:** abslog, plus merging a kept group into an earlier kept table when all its rows are close. Merges need the same keep flag and output layout factor;
- **sites:** groups, plus folding an explicit site into a kept table whose row is close. This applies only to products with no output layout.

The counters are per round, for the third round of each run.

| Variant | ebola_362 | rsv_a_1000 | ncov_500 | mpox_500 |
| --- | ---: | ---: | ---: | ---: |
| base, search | 13.0 s | 52.3 s | 55.8 s | 234 s (10 rounds) |
| abslog, search | 6.5 s | 37.7 s | 24.5 s | 119 s (8 rounds) |
| groups, search | 6.5 s | 37.7 s | 24.1 s | 306 s |
| sites, search | 6.0 s | 37.8 s | 23.4 s | 328 s |
| abs, search | **4.8 s** | **36.5 s** | **17.6 s** | **72 s** |
| base, peak memory | 81 MB | 157 MB | 100 MB | 204 MB |
| abslog, peak memory | 48 MB | 110 MB | 54 MB | 167 MB |
| base, groups / tables / explicit sites | 486k / 335k / 742k | 216k / 157k / 3.45M | 1.09M / 786k / 1.18M | 6.58M / 3.24M / 2.22M |
| abslog | 148k / 38k / 498k | 121k / 59k / 1.88M | 356k / 97k / 437k | 3.39M / 1.41M / 1.38M |
| groups | 126k / 21k / 498k | 101k / 41k / 1.88M | 321k / 69k / 437k | 2.65M / 394k / 1.38M |
| sites | 126k / 21k / 497k | 102k / 41k / 1.85M | 323k / 70k / 388k | 2.67M / 395k / 536k |
| abs | 47k / 17k / 482k | 101k / 52k / 1.72M | 126k / 63k / 381k | 2.02M / 34k / 362k |

Every variant gives the same number of moves and the same final likelihood within 0.003, on each dataset. The mpox_500 base run made one more move, of gain 0.001, in its second cycle. The final trees differ from the base trees only in splits on edges shorter than `1e-7`. A build ran during part of the sites runs, so their times are less reliable.

- **The absolute limit on probability rows is the big win.** Search time halves on ebola_362 and ncov_500, and falls by about 30 % on rsv_a_1000. Peak memory falls by 18 % (mpox_500) to 46 %. This agrees with the [fold-tolerance report](2026-12-29-fold-tolerance-spr.md).
- **The absolute limit on log-space products adds another 25 % to 40 %**, and halves mpox_500 again. It is not exact in general: division can recover a rare state that the absolute limit folded away in log space. This is the case of `test_missing_sibling_outside_odds`.
- **Merging groups and folding explicit sites cut tables by 30 % to 70 % but save no time.** On mpox_500 the merge lookup was slower than the work it saved, because its bucket key was the first entry of a row, which saturated rows share. [Hashed merging](#hashed-merging) repeats the run with a key of all entries.

### Hashed merging

The merge key was changed to the absolute-limit buckets of every entry of every row. Close rows across a bucket boundary are then missed, but the lookup takes constant time. The variants were abslog with explicit sites folded only (sites only), with groups merged (groups), and with both (both). Counts are for the third round.

| Variant | ebola_362 | rsv_a_1000 | ncov_500 | mpox_500 |
| --- | ---: | ---: | ---: | ---: |
| abslog | 6.5 s | 37.7 s | 24.5 s | 119 s |
| sites only | 6.6 s | 36.3 s | 26.4 s | 123 s |
| groups | 6.5 s | 36.1 s | 25.3 s | 118 s |
| both | 6.5 s | 36.2 s | 24.7 s | 120 s |
| abslog, tables / explicit sites | 38k / 498k | 59k / 1.88M | 97k / 437k | 1.41M / 1.38M |
| both, tables / explicit sites | 23k / 498k | 42k / 1.86M | 73k / 409k | 1.10M / 547k |

Moves, final likelihoods and peak memory are the same as abslog. The mpox_500 slowdown is gone, and nothing is faster. Folding explicit sites removes 60 % of them on mpox_500 and saves nothing there either.

Merging comes too late to save time. `combine_messages` forms and normalizes the rows of a group or site before it can compare them, and that is where its time goes. Merging only lightens the consumers of the product, and on these trees those are cheap. Fewer rows would need fewer groups to be formed in the first place, which is what the absolute limit does.

## Accuracy tests

The accuracy filter was `marginal::sparse::__tests__ storage::__tests__ test_prop_marginal_dense_sparse_simulated test_transition_counts_dense_sparse test_marginal_shared ancestral::__tests__ optimize::topology regraft rounds`, 897 tests.

| Variant | Failed | Tests |
| --- | ---: | --- |
| base | 0 | |
| abslog, abs | 3 | `test_missing_sibling_outside_odds`, `gap_free_consistency`, `agree_on_likelihood_with_default_folding` |
| groups, sites | 4 | the three above, and `test_interning_the_full_product_changes_no_score` |
| relative limit, with groups and sites merged | 1 | `test_interning_the_full_product_changes_no_score` |

The merging variants ran with the first-entry key, after a fix for an overflow of the bucket at the saturated extreme.

- **The three failures of the absolute limit are expected.** `gap_free_consistency` asks for agreement to `1e-14`. The default-folding test allows `1e-6` and misses by `1.1e-6` on a 1343-unit likelihood. `test_missing_sibling_outside_odds` compares rows of a sibling with odds below the absolute limit.
- **The fourth failure is no loss of accuracy.** Merging already removes the duplicate tables that the interning test looks for.
- **Merging adds no other failure**, with or without the relative limit.

## Where the time goes now

Measured with `perf record --call-graph lbr` on one search cycle, as inclusive shares of the samples of the whole run. Columns marked abslog ran with that variant, the others at the standard rule.

| | ncov_500 | ncov_500 abslog | rsv_a_1000 abslog | mpox_500 |
| --- | ---: | ---: | ---: | ---: |
| `candidates` (the search) | 86 % | 89 % | 66 % | 72 % |
| `vertex_product_inner`, products on the walk and in passes | 61 % | 63 % | 30 % | 79 % |
| `combine_messages` | 40 % | 38 % | 17 % | 57 % |
| `group_specs` | 11 % | 11 % | 1 % | 14 % |
| `candidate_sites` | 12 % | 14 % | 14 % | 9 % |
| `PathStates::overrides` | 11 % | 13 % | 11 % | 7 % |
| `fit_lengths` | 16 % | 15 % | 42 % | 6 % |
| `rows_log_lh`, within `fit_lengths` | 12 % | 10 % | 32 % | 4 % |

- **On ncov_500 and mpox_500, products on the walk dominate.** Within `combine_messages`, normalization and counting the states of ranges (`count_ancestral_states`) are the largest parts. Both are work per table, which merging tables did not reduce enough to show.
- **On rsv_a_1000, fitting the shortlist is the largest part**: 42 %. Of that, 32 % is `rows_log_lh`, which, at every trial length, propagates every arm of every explicit row, including the arms whose transition the trial leaves unchanged. rsv_a_1000 has the most explicit sites: 1.9 million per round at abslog.
- **Reading states along the path** (`candidate_sites` and `overrides`) is 20 % to 25 % on every dataset. It walks up to the stored states and subtracts ranges for every product.

## Open items

- [Fold before division](../issues/M-spr-fold-before-division.md): check the saturation fold with indels and mixed rates.
- [Late-round scans](../issues/M-spr-late-round-search.md): test a local-first policy end to end.
- **The relative limit:** the case for an absolute-only rule for probability rows is stronger now. It is 30 % to 50 % faster, and its three failures are known.

> [!IMPORTANT]
> **Decision required.** Change the [folding rule](../decisions/sparse-fold-relative-tolerance.md) to an absolute limit for probability rows only, keeping the relative limit for log-space products. Before that, the default-folding likelihood test needs a budget based on the absolute limit and the number of sites.

- **Explicit rows in fits:** in `rows_log_lh`, form the product of the arms a fit does not vary once per row and candidate, and propagate only the varied arm at each trial length. That addresses the largest cost on rsv_a_1000 and changes no result.
- **Merging:** not worth its complexity. With either key it saves no time.
