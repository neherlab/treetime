# Sparse Likelihood Streamlining, Profile, and Approximate Group-Folding Exploration

31 December 2026. Branch `sparse-spr`, measured on top of commit `5aae62e8c` (persistent `CompositionIndex`, streamlined `RangedTables` + `CursorSweep`, and profile dictionary merging).

## Executive Summary

1. **Line (i) — Streamlining & removing obsolete paths**: Replacing the remaining legacy `PathStates::overrides` hot paths with `CompositionIndex` traversals (`ancestral_non_canonical_ranges`, `for_each_ancestral_point`, `for_each_ancestral_range`), deduplicating `ReadThrough`/`collecting_obs` and `MissingRows::restrict`, borrowing `LogProbability` `Multiply` operands zero-copy (`LogTables::Borrowed`), and evaluating `Walk::attachment_log_lh` via a scalar-only `combine_messages_log_lh` (skipping zero-count group rows and all output table/dictionary/map assembly) reduced single-thread first-round SPR search time by **7–15%** across all four benchmarks and marginal pass time on `mpox_500` by **15%** — with **bit-identical** likelihoods, candidates, and batch gains.
2. **Line (ii) — Updated profile**: Combined with the preceding `CompositionIndex` and dictionary-merging work (`8736b4ffd` → current), first-round search is now **3.2× faster on mpox** (`14.1 s → 4.4 s`), **1.9× on Ebola** (`1.8–2.0 s → 0.95 s`), **1.6× on SC2** (`2.4 s → 1.5 s`), and **1.5× on RSV A** (`10.8 s → 7.0 s`). Remaining bottlenecks split cleanly by regime:
   - **RSV A**: `fit` (`Trials` + `Contributions` + `Fit`) is **66.9%** of search; `perf cycles:u` shows ~35% of CPU cycles in BLAS `cblas_dgemv` / `ndarray` 4-element `Array1` overhead inside `rows_log_lh` and `fit_lengths`.
   - **Mpox / Ebola / SC2**: `division` (**32–34%** of search) and `Evaluate` + `Explicit` + `Sweep` (**35–40%** combined) dominate, while `CompositionIndex` (`query_node::<Dna4>`) is down to **2.1%** of cycles on mpox.
3. **Line (iii) — Approximate group folding**: **Do not loosen production group folding beyond `1e-8`.**
   - Exact-bit and `1e-8` merging already capture nearly all safe payload reduction (`mpox` search groups: `1.48M` off → `910k` exact → `902k` at `1e-8`, with zero candidate drift).
   - Mild loosening (`0.1 / L` ≈ `5e-7–6.6e-6`, or `1e-6`) reduces stored tables by **25–43%** but cuts search time by only **1.5–8%** (only **−1.5%** on mpox, because merging non-default dictionary entries does not remove span boundaries or `Factor::Missing` intervals).
   - Looser tolerances (`1e-5`–`1e-2`) trigger a sharp accuracy cliff: tree `log_lh` errors grow from `1e-3` to `1–347` log units, candidate lists inflate (`72–526` additional keys beyond the standard set), standard candidate recovery drops, and fresh-standard-pass proposed-batch gains degrade (up to **−7.8** on mpox GTR and **−114.6** on RSV A).
   - Post-propagation normalized merging (`prop_norm`) finds **0** additional collapsible tables at `1e-8` across all four datasets (`368,677` propagated walk tables checked) and only starts collapsing at `1e-7–1e-6`, where it would also require `CompositionIndex` counting inside `propagate_raw` to maintain exact $\Delta B$.

---

## 1. Line (i) Streamlining Changes & Before/After Impact

### Changes Implemented (strictly behavior-preserving)

- **`CompositionIndex` direct state & gap queries** (`packages/treetime/src/partition/storage/composition_index.rs`, `path_states.rs`):
  - Added `ancestral_non_canonical_ranges` (O(1) branch skip when `sum(totals) == span` and O(1) prefix-sum skip across canonical literal interiors, cutting 200 × 1M-bp indel gap checks to <1 ms), replacing `PathStates::overrides` in `PathSeq::ancestral_gaps`.
  - Added `for_each_ancestral_point` (single sorted-point arena descent) and `for_each_ancestral_range`, replacing `PathStates::overrides` in `candidate_sites` relabeling (in-place via `CandidateSites::relabel_sorted_points`), `fold_saturated`, `forward.rs::edge`, `collect_changes`, and `sequences.rs::likelihood_keys`.
  - Gated `PathStates::readable` / `collect_readable` to `#[cfg(test)]` (`OnceLock`, used only by the test oracle `count_legacy`) and eliminated duplicate `SparseTreeSources::new` calls on cold `CompositionIndex` cache misses (`composition_index_with_sources`).
- **Helper deduplication**:
  - Unified `ReadThrough::new` (`vertex.rs`) and `collecting_obs` (`placement.rs`) around shared `inherited_composition`.
  - Rewrote `MissingRows::restrict` (`storage/sparse.rs`) using `RangedTables::partition_domain`.
- **Zero-copy & scalar-only message evaluation** (`message.rs`, `vertex.rs`, `placement.rs`):
  - Added `LogTables::Borrowed` so `LogProbability` `Multiply` operands (`full` in every division product) are read directly with zero `map_dis` clone.
  - Added `combine_messages_log_lh` / `vertex_log_lh_with_sequence` for `Walk::attachment_log_lh`: computes bit-identical scalar `log_lh` without allocating `ProfileDict`, `RangedTables`, or `VarPosMap`, skipping fold checks and skipping zero-count group rows.
  - Moved `log_tables[index].as_ref().at(pos)` inside the `else` branch in explicit-site loops so sites present in `operand.message.variable` avoid unnecessary span binary searches.

### End-to-End Uninstrumented Timings (`RAYON_NUM_THREADS=1`, release)

All runs produce identical `log_lh`, candidates, chosen moves, and realised gains (`ebola_362`: `+2.596`, `ncov_500`: `+46.208`, `mpox_500`: `+3.917`, `rsv_a_1000`: `+19.548`).

| Dataset | Stage | Dec 30 (`8736b4ffd`) | Baseline (`5aae62e8c`) | Streamlined (Phase B) | Phase B Δ | Total vs Dec 30 |
|---|---|---:|---:|---:|---:|---:|
| `ebola_362` | First pass | 95 ms | 64.8 ms | **62.4 ms** | −3.7% | 1.52× |
| `ebola_362` | Round 0 search | 1,800 ms | 1,100 ms | **952.3 ms** | −13.4% | 1.89× |
| `ebola_362` | Round 0 apply | — | 70.1 ms | **67.6 ms** | −3.6% | — |
| `ncov_500` | First pass | 121 ms | 71.9 ms | **69.1 ms** | −3.9% | 1.75× |
| `ncov_500` | Round 0 search | 2,400 ms | 1,700 ms | **1,500 ms** | −11.8% | 1.60× |
| `ncov_500` | Round 0 apply | — | 75.5 ms | **72.5 ms** | −4.0% | — |
| `mpox_500` | First pass | 1,448 ms | 482.1 ms | **411.1 ms** | −14.7% | 3.52× |
| `mpox_500` | Round 0 search | 14,100 ms | 4,700 ms | **4,400 ms** | −6.4% | 3.20× |
| `mpox_500` | Round 0 apply | — | 484.9 ms | **419.9 ms** | −13.4% | — |
| `rsv_a_1000` | First pass | 511 ms | 321.2 ms | **306.2 ms** | −4.7% | 1.67× |
| `rsv_a_1000` | Round 0 search | 10,800 ms | 8,100 ms | **7,000 ms** | −13.6% | 1.54× |
| `rsv_a_1000` | Round 0 apply | — | 342.2 ms | **330.3 ms** | −3.5% | — |

### Targeted Primitive Speedups (`SPR_PRIMITIVES=detail`, search ms)

| Operation | `ebola_362` | `ncov_500` | `mpox_500` | `rsv_a_1000` |
|---|---:|---:|---:|---:|
| `Labels` (relabeling) | 27.6 → **11.8 ms** (2.3×) | 152.1 → **26.4 ms** (5.8×) | 135.1 → **40.4 ms** (3.3×) | 968.9 → **76.6 ms** (**12.6×**) |
| `ReadThrough` (obs prep) | 19.9 → **8.5 ms** (2.3×) | 11.2 → **5.1 ms** (2.2×) | 120.7 → **9.1 ms** (**13.2×**) | 32.5 → **11.8 ms** (2.8×) |
| `LogTables` (borrowed full) | 47.2 → **30.9 ms** (−35%) | 52.7 → **30.0 ms** (−43%) | 131.6 → **67.8 ms** (−48%) | 31.5 → **25.0 ms** (−21%) |
| `attachment` caller total | 339.8 → **215.7 ms** (−37%) | 297.1 → **209.4 ms** (−30%) | 700.8 → **572.2 ms** (−18%) | 845.7 → **417.9 ms** (−51%) |
| `FoldSaturated` | 2.7 → **1.8 ms** | 9.8 → **3.7 ms** (2.6×) | 13.8 → **8.3 ms** (1.7×) | 36.3 → **6.6 ms** (5.5×) |

On `mpox_500` marginal pass (`detail`), `LogTables` dropped **8.9×** (`26.5 ms → 3.0 ms`).

---

## 2. Line (ii) Current Profile (Post-Phase B)

### Exclusive Search Time by Operation (`SPR_PRIMITIVES=detail`)

| Operation | `ebola_362` (1.13 s) | `ncov_500` (1.66 s) | `mpox_500` (4.91 s) | `rsv_a_1000` (7.16 s) |
|---|---:|---:|---:|---:|
| `Trials` (fit objective) | 5.5% (63 ms) | 13.3% (221 ms) | 7.5% (369 ms) | **48.5%** (3,472 ms) |
| `Contributions` (fit deriv) | 2.6% (29 ms) | 4.5% (75 ms) | 2.5% (122 ms) | **13.8%** (986 ms) |
| `Evaluate` (group rows) | **16.4%** (185 ms) | **15.2%** (252 ms) | **15.9%** (780 ms) | 1.1% (79 ms) |
| `Explicit` (site eval/fold) | 4.6% (52 ms) | 9.5% (158 ms) | **14.2%** (696 ms) | 7.0% (503 ms) |
| `Sweep` (`CursorSweep`) | **13.0%** (147 ms) | 7.1% (119 ms) | **10.0%** (491 ms) | 0.7% (47 ms) |
| `Counts` (`CompositionIndex`) | **11.3%** (128 ms) | 8.4% (140 ms) | 7.3% (357 ms) | 0.8% (60 ms) |
| `Product` (loop/setup) | 10.0% (113 ms) | 8.4% (139 ms) | 7.4% (366 ms) | 1.0% (69 ms) |
| `Candidates` (collect/sort) | 3.5% (40 ms) | 5.4% (90 ms) | 8.2% (403 ms) | 3.9% (283 ms) |
| `Parsimony` | 7.3% (82 ms) | 6.4% (107 ms) | 6.9% (337 ms) | 5.3% (377 ms) |
| `Saturated` (bound sweep) | 0.4% (4 ms) | 0.4% (6 ms) | 4.7% (233 ms) | 0.2% (11 ms) |
| `Propagate` | 5.6% (63 ms) | 3.7% (61 ms) | 2.7% (134 ms) | 2.4% (169 ms) |
| `Labels` | 1.0% (12 ms) | 1.6% (26 ms) | 0.8% (40 ms) | 1.1% (77 ms) |
| `LogTables` | 2.7% (31 ms) | 1.8% (30 ms) | 1.4% (68 ms) | 0.3% (25 ms) |
| `Dict` + `Index` | 3.3% (37 ms) | 1.1% (19 ms) | 2.5% (125 ms) | 0.2% (12 ms) |
| `Fit` + `Ridge` (solver/setup) | 2.0% (23 ms) | 3.1% (51 ms) | 1.2% (60 ms) | 4.6% (330 ms) |
| `Other` | 8.6% (97 ms) | 8.1% (134 ms) | 5.3% (262 ms) | 7.6% (541 ms) |

### Exclusive Search Time by Caller (`--by kind`)

| Caller | `ebola_362` | `ncov_500` | `mpox_500` | `rsv_a_1000` |
|---|---:|---:|---:|---:|
| `division` | **34.4%** | **34.3%** | **32.2%** | 2.7% |
| `fit` | 10.1% | 20.9% | 11.2% | **66.9%** |
| `attachment` | 19.0% | 12.6% | 11.6% | 5.8% |
| `full_product` | 6.9% | 6.4% | 16.5% | 1.3% |
| `narrow_product` | 9.3% | 8.1% | 13.9% | 6.7% |
| `parsimony` | 7.3% | 6.4% | 6.9% | 5.3% |
| `other` + `walk` + `rows` | 13.1% | 11.3% | 7.7% | 11.4% |

*Note on `Sweep` vs `Product` timers*: `Sweep` covers `CursorSweep` setup and eager grouping up to `factor_budget`; once the budget is exhausted (e.g. wide mpox polytomies), deferred iteration through the chained `CursorSweep` iterator is charged to `Product`.

### Uninstrumented `perf record -e cycles:u -F 999` Top Symbols (Phase B)

- **`rsv_a_1000`**: `dgemv_n_SKYLAKEX` (7.8%), `ndarray::offset_from_low_addr_ptr` (5.7%), `cblas_dgemv` (5.4%), `__ieee754_log_fma` (4.7%), `general_mat_vec_mul_impl` (3.8%), `ArrayBase::MulAssign` (2.5%), `Dimension::strides_equivalent` (2.4%), `ArrayRef::dot` (2.2%), `_rjem_sdallocx` (2.1%), `dscal_k_SKYLAKEX` (2.1%), `RawVecInner::try_allocate_in` (1.7%). These flat-symbol shares point strongly to 4-element `Array1` heap allocation and BLAS dispatch overhead inside `rows_log_lh` and `fit_lengths`, though call-stack attribution and an alternating A/B benchmark are needed to measure the actual wall-time reduction.
- **`mpox_500`**: `combine_messages` (7.1%), `range_position`/`range_contains` binary searches (6.4%), `AsciiTable<bool>::index` + `AsciiChar` conversions (6.2%), `CursorSweep::next` (2.2%), `__ieee754_exp_fma` (2.2%), `SharedProfiles::index` (2.1%), `add_log` (2.1%), `composition_index::query_node::<Dna4>` (2.1%), `memmove` (1.9%).

---

## 3. Line (iii) Approximate Group-Folding Exploration

### 3.1 Shadow Distance Census (at current `1e-8` production behavior)

For every probability-space message built in the marginal pass (`pass`) and SPR walk (`division`, `narrow product`), plus every propagated message normalized post-`propagate_raw` (`prop_norm`), we measured how many retained ranged tables lie within tolerance `tol` (with zero-matches-zero) of `default` or an earlier peer in the same message. Format: `collapsible_any (collapsible_into_default)`.

| Dataset (Model) | Phase | Messages | Tables | Spans | `1e-8` | `0.1/L` | `1e-6` | `1e-5` | `1e-4` | `1e-3` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ebola_362` (JC69, `0.1/L=5.3e-6`) | `pass` | 552 | 2,048 | 4,675 | 0 (0) | 645 (371) | 510 (371) | 645 (371) | 1,124 (549) | 1,977 (1,642) |
| `ebola_362` (JC69) | `walk:div` | 3,687 | 75,242 | 169,074 | 0 (0) | 19,528 (1,742) | 9,123 (1,742) | 19,532 (1,742) | 41,146 (3,953) | 74,240 (42,462) |
| `ebola_362` (JC69) | `walk:prop_norm` | 10,565 | 137,459 | 332,480 | 0 (0) | 35,188 (4,385) | 18,145 (4,385) | 35,192 (4,385) | 72,787 (9,023) | 133,128 (76,278) |
| `ncov_500` (JC69, `0.1/L=3.3e-6`) | `pass` | 772 | 1,661 | 4,349 | 0 (0) | 832 (714) | 832 (714) | 834 (714) | 1,246 (1,068) | 1,633 (1,605) |
| `ncov_500` (JC69) | `walk:div` | 5,813 | 39,703 | 62,499 | 0 (0) | 18,439 (4,599) | 18,438 (4,599) | 18,445 (4,599) | 26,112 (11,185) | 35,695 (31,144) |
| `ncov_500` (JC69) | `walk:prop_norm` | 15,878 | 80,334 | 156,393 | 0 (0) | 34,536 (11,797) | 34,532 (11,797) | 34,567 (11,797) | 52,968 (27,946) | 74,305 (65,913) |
| `mpox_500` (JC69, `0.1/L=5.1e-7`) | `pass` | 689 | 1,503 | 22,410 | 0 (0) | 268 (196) | 273 (201) | 623 (400) | 1,279 (1,182) | 1,348 (1,321) |
| `mpox_500` (JC69) | `walk:div` | 20,470 | 27,258 | 209,530 | 0 (0) | 2,929 (321) | 2,933 (321) | 4,474 (1,212) | 7,389 (5,333) | 8,503 (7,909) |
| `mpox_500` (JC69) | `walk:prop_norm` | 23,972 | 67,029 | 1,230,323 | 0 (0) | 11,126 (1,118) | 11,184 (1,118) | 31,017 (11,369) | 59,851 (51,076) | 64,826 (63,104) |
| `mpox_500` (GTR, `0.1/L=5.1e-7`) | `walk:div` | 20,470 | 74,210 | 306,686 | 0 (0) | 2,938 (327) | 2,950 (327) | 4,485 (1,229) | 7,385 (5,186) | 8,506 (7,912) |
| `rsv_a_1000` (JC69, `0.1/L=6.6e-6`) | `pass` | 2,482 | 5,825 | 14,004 | 0 (0) | 3,635 (3,115) | 3,087 (2,523) | 3,703 (3,169) | 4,098 (3,604) | 5,018 (4,685) |
| `rsv_a_1000` (JC69) | `walk:narrow` | 7,232 | 27,660 | 59,371 | 0 (0) | 10,272 (5,324) | 7,925 (4,075) | 10,679 (5,456) | 13,043 (6,663) | 17,179 (11,551) |
| `rsv_a_1000` (JC69) | `walk:prop_norm` | 21,985 | 83,855 | 162,287 | 0 (0) | 35,282 (21,346) | 27,354 (16,647) | 36,445 (21,817) | 44,159 (26,246) | 58,379 (42,698) |

Key observation from the shadow census:
- Across all **368,677** propagated walk tables (`walk:prop_norm`), **0** are collapsible at `1e-8` even after normalization.
- At `0.1/L`–`1e-6`, most collapsible tables in `division` are **peer-to-peer** rather than default-collapsible (e.g. Ebola `19,528` any vs `1,742` default; mpox `2,929` any vs `321` default). Peer-to-peer merging shrinks the profile dictionary without eliminating non-adjacent span endpoints in `CursorSweep`.

### 3.2 Live A/B Tolerance Sweep (`grp:*` = ranged groups only, explicit fixed at `1e-8`; `all:*` = uniform `FoldTolerance`)

`lh_err_exact` is the marginal-pass log-likelihood minus `FoldTolerance::EXACT`. Candidate comparison keys moves by `(pruned, target)`: `rec` is the count of standard (`1e-8`) candidate keys recovered, `extra` is the count of additional keys absent from the standard list (which can mix scoring-error false positives with moves uncovered by a different shortlist), and `Max gain err` is computed over shared keys only. `std_gain` evaluates the **entire proposed batch** under a fresh standard (`1e-8`) marginal pass *before* production `accept_by_halving` rollback/halving (`gain_diff` = difference vs `1e-8` baseline). Note also that this sweep changes both the persistent marginal pass and transient walk together; separating accurate persistent messages from looser transient walk products with fixed-length individual standard rescoring and home-placement offset checks remains an open follow-up if approximate search is revisited.

#### `ebola_362` (JC69, `L = 19,006`, `0.1/L = 5.26e-6`; baseline: 9 cands, 4 chosen, `std_gain = 2.5956`)

| Policy | Pass ms | Stored tbls | Spans | `lh_err_exact` | Search ms | Groups | Cands (rec/FP) | Max gain err | `chosen_eq` | `std_gain` (Δ) |
|---|---:|---:|---:|---:|---:|---:|---|---:|---|---:|
| `grp:off` | 60.2 | 13,300 | 27,543 | `+1.93e-5` | 971 | 323,463 | 9 (9/9, 0) | `1.5e-11` | true | `2.5956` (+0.000) |
| `grp:1e-8` (cur) | 63.6 | 12,860 | 27,345 | `+1.93e-5` | 998 | 319,771 | 9 (9/9, 0) | `0.0e0` | true | `2.5956` (+0.000) |
| `grp:0.1/L` | 56.9 | 9,582 | 26,595 | `+2.36e-4` | 916 | 262,841 | 9 (9/9, 0) | `5.3e-6` | true | `2.5956` (+0.000) |
| `grp:1e-4` | 49.3 | 5,526 | 25,561 | `+1.45e-1` | 821 | 194,453 | 84 (7/9, 77) | `2.6e-4` | false | `2.5829` (−0.013) |
| `grp:1e-3` | 37.1 | 570 | 733 | `-6.95e0` | 616 | 96,799 | 148 (6/9, 142) | `5.7e-3` | false | `1.8356` (−0.760) |
| `all:0.1/L` | 57.9 | 9,582 | 26,595 | `+3.62e-4` | 933 | 262,901 | 9 (9/9, 0) | `1.2e-5` | true | `2.5956` (+0.000) |
| `all:1e-4` | 48.1 | 5,526 | 25,561 | `-4.13e-1` | 811 | 194,569 | 89 (7/9, 82) | `2.6e-4` | false | `2.4428` (−0.153) |

*(Under nonuniform GTR on `ebola_362`, baseline has 279 cands, 47 chosen, `std_gain = 11.1434`: already at `grp:0.1/L`, recall drops to `252/279` with 28 FP and `std_gain` loses `−0.152`; at `grp:1e-4`, recall is `157/279` with 137 FP and `−0.800`.)*

#### `ncov_500` (JC69, `L = 29,903`, `0.1/L = 3.34e-6`; baseline: 18 cands, 7 chosen, `std_gain = 46.2081`)

| Policy | Pass ms | Stored tbls | Spans | `lh_err_exact` | Search ms | Groups | Cands (rec/FP) | Max gain err | `chosen_eq` | `std_gain` (Δ) |
|---|---:|---:|---:|---:|---:|---:|---|---:|---|---:|
| `grp:off` | 71.4 | 7,796 | 12,185 | `-7.47e-5` | 1,485 | 408,428 | 18 (18/18, 0) | `2.9e-4` | false | `46.2081` (+0.000) |
| `grp:1e-8` (cur) | 69.1 | 5,960 | 11,356 | `+2.15e-4` | 1,452 | 378,222 | 18 (18/18, 0) | `0.0e0` | true | `46.2081` (+0.000) |
| `grp:0.1/L` | 63.2 | 3,388 | 8,488 | `-1.24e-3` | 1,347 | 317,481 | 18 (18/18, 0) | `1.3e-3` | false | `46.2081` (+0.000) |
| `grp:1e-4` | 58.2 | 1,797 | 4,811 | `-1.25e1` | 1,244 | 265,771 | 225 (12/18, 213) | `1.8e0` | false | `43.0021` (−3.206) |
| `grp:1e-3` | 49.5 | 29 | 281 | `-3.19e1` | 1,074 | 211,179 | 470 (11/18, 459) | `1.8e0` | false | `42.4792` (−3.729) |
| `all:0.1/L` | 61.9 | 3,391 | 8,493 | `-1.70e-3` | 1,324 | 317,381 | 18 (18/18, 0) | `1.2e-1` | false | `46.2081` (+0.000) |
| `all:1e-4` | 51.8 | 1,799 | 4,813 | `-1.71e1` | 1,119 | 265,967 | 153 (12/18, 141) | `7.4e-1` | false | `42.9167` (−3.291) |

#### `mpox_500` (JC69, `L = 197,209`, `0.1/L = 5.07e-7`; baseline: 11 cands, 1 chosen, `std_gain = 3.9170`)

| Policy | Pass ms | Stored tbls | Spans | `lh_err_exact` | Search ms | Groups | Cands (rec/FP) | Max gain err | `chosen_eq` | `std_gain` (Δ) |
|---|---:|---:|---:|---:|---:|---:|---|---:|---|---:|
| `grp:off` | 472.1 | 8,568 | 47,556 | `-1.71e-3` | 5,214 | 1,476,579 | 11 (11/11, 0) | `2.1e-5` | true | `3.9170` (+0.000) |
| `grp:exact` | 440.9 | 8,299 | 47,277 | `-1.71e-3` | 4,761 | 909,829 | 11 (11/11, 0) | `2.1e-5` | true | `3.9170` (+0.000) |
| `grp:1e-8` (cur) | 470.4 | 3,982 | 41,638 | `-1.77e-3` | 4,683 | 901,525 | 11 (11/11, 0) | `0.0e0` | true | `3.9170` (+0.000) |
| `grp:0.1/L` | 464.7 | 2,694 | 40,416 | `-1.09e-2` | 4,614 | 887,570 | 10 (10/11, 0) | `1.8e-3` | true | `3.9170` (+0.000) |
| `grp:1e-5` | 415.3 | 1,951 | 32,521 | `-1.58e0` | 4,432 | 857,151 | 156 (8/11, 148) | `1.6e-1` | false | `3.8395` (−0.078) |
| `grp:1e-4` | 307.9 | 653 | 13,149 | `-1.58e1` | 3,633 | 642,391 | 279 (8/11, 271) | `1.3e0` | false | `6.8878` (+2.971)* |
| `grp:1e-2` | 297.1 | 117 | 832 | `-3.31e1` | 3,532 | 605,962 | 311 (8/11, 303) | `1.2e1` | false | `6.6630` (+2.746)* |
| `all:0.1/L` | 432.9 | 2,694 | 40,416 | `-1.09e-2` | 4,556 | 887,485 | 10 (9/11, 1) | `1.8e-3` | true | `3.9170` (+0.000) |

*\*Note: On `mpox_500` JC69 at `1e-4..1e-2`, the 15–33 log-unit folding error pushed sub-threshold moves above `min_gain` and changed the greedy selection footprint; on `mpox_500` nonuniform GTR (423 cands, 56 chosen, `std_gain = 31.6194`), the same `grp:1e-5 / 1e-4 / 1e-3` errors lose **−1.10 / −3.93 / −7.81** log units of standard realised gain.*

#### `rsv_a_1000` (JC69, `L = 15,225`, `0.1/L = 6.57e-6`; baseline: 35 cands, 14 chosen, `std_gain = 19.5481`)

| Policy | Pass ms | Stored tbls | Spans | Explicit | `lh_err_exact` | Search ms | Groups | Cands (rec/FP) | Max gain err | `std_gain` (Δ) |
|---|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|
| `grp:off` | 319.7 | 14,028 | 22,436 | 220,184 | `-7.01e-4` | 6,843 | 140,246 | 35 (35/35, 0) | `2.1e-5` | `19.5481` (+0.000) |
| `grp:1e-8` (cur) | 307.5 | 10,701 | 19,359 | 220,221 | `-6.81e-4` | 6,764 | 122,089 | 35 (35/35, 0) | `0.0e0` | `19.5481` (+0.000) |
| `grp:1e-6` | 297.2 | 7,463 | 12,971 | 223,167 | `-1.69e-3` | 7,162 | 93,680 | 37 (35/35, 2) | `7.0e-4` | `19.5481` (+0.000) |
| `grp:0.1/L` | 294.7 | 6,428 | 11,702 | 224,866 | `-4.57e-2` | 6,566 | 85,675 | 80 (35/35, 45) | `3.0e-2` | `19.5422` (−0.006) |
| `grp:1e-4` | 313.8 | 5,120 | 10,507 | 226,065 | `-1.56e0` | 7,318 | 75,668 | 262 (34/35, 228) | `2.2e-1` | `19.5331` (−0.015) |
| `grp:1e-2` | 282.3 | 115 | 397 | 223,168 | `-3.47e2` | 6,768 | 33,717 | 537 (11/35, 526) | `2.7e1` | `-95.0741` (**−114.6**) |
| `all:0.1/L` | 242.3 | 6,438 | 11,713 | 146,511 | `-2.77e-1` | 5,611 | 85,953 | 331 (35/35, 296) | `1.0e-1` | `19.5261` (−0.022) |
| `all:1e-4` | 203.9 | 5,129 | 10,520 | 110,965 | `-7.53e0` | 4,877 | 76,296 | 401 (33/35, 368) | `1.0e0` | `18.2591` (−1.289) |

### Why Approximate Group Folding Yields Diminishing Returns

1. **High residual group floor on mpox**: Even folding 97% of stored tables and 98% of stored spans (`grp:1e-2`) only cuts search groups from `902k → 606k` (−33%) and search time by 25%. This indirectly suggests that a large fraction of remaining boundaries come from `Factor::Missing` (`child_no_data`) transitions rather than foldable profile differences (though direct boundary-cause accounting on matched products would be needed to quantify the exact split; see Section 4 below where `-50` saturation clipping directly cut mpox search groups from `902k → 212k`).
2. **Dictionary merging vs span removal**: At safe tolerances (`0.1/L`–`1e-6`), most collapsible tables match another *non-default* table rather than `default`, shrinking the dictionary without removing span boundaries in `CursorSweep`.
3. **Count-weighted amplification of group errors**: Unlike a single explicit site (weight 1), a ranged group multiplies any probability error $\varepsilon$ by thousands of sites $n_s$. Even $\varepsilon = 10^{-5}$ over $10^5$ sites produces $O(1)$ log-likelihood errors, inflating candidate lists past `min_gain = 1e-3` (which also wastes shortlist fitting time on RSV A).

---

## 4. Polytomy Saturation Clipping in Marginal Passes & Tighter Cutoff (`-50`)

Follow-up experiment wiring `saturated_ranges` + `fold_saturated_at` into `backward.rs` and `forward.rs` (including root `gtr_weight` spread accounting and a `non_char` guard so `forward_div` never drops unknown-site explicit rows) and sweeping the saturation log-gap cutoff from `-750` (exact IEEE-754 underflow) down to `-35` while keeping `-750` whenever `fold.absolute == 0.0` (`FoldTolerance::EXACT`).

### Sweep Summary (`RAYON_NUM_THREADS=1`, release, JC69 + nonuniform GTR)

| Dataset (Model) | Config | Pass ms | `d_750` (`log_lh`) | Search ms | Groups | Expl evals | Recall / FP | Max gain err | `chosen_eq` | `std_gain` (Δ) |
|---|---|---:|---:|---:|---:|---:|---|---:|---|---:|
| `mpox_500` (JC69) | `-750 (no_pass)` | 414.6 | `0` | 4,276 | 901,525 | 840,368 | 11/11, 0 | `0` | true | `3.9170` (+0.000) |
| `mpox_500` (JC69) | `-750 (pass)` | **111.1** | `+4.1e-9` | 4,276 | 901,525 | 840,382 | 11/11, 0 | `4.1e-9` | true | `3.9170` (+0.000) |
| `mpox_500` (JC69) | `-150 (pass)` | 106.1 | `+4.2e-9` | 3,528 | 343,365 | 812,022 | 11/11, 0 | `4.3e-9` | true | `3.9170` (+0.000) |
| `mpox_500` (JC69) | **`-50 (pass)`** | **94.9** (**4.4×**) | `+4.2e-9` | **3,275** (−23%) | **212,088** (−77%) | 708,966 | 11/11, 0 | `4.3e-9` | true | `3.9170` (+0.000) |
| `mpox_500` (JC69) | `-40 (pass)` | 92.4 | `+4.2e-9` | 3,220 | 186,302 | 704,477 | 11/11, 0 | `4.2e-9` | true | `3.9170` (+0.000) |
| `mpox_500` (GTR) | `-750 (no_pass)` | 443.1 | `0` | 4,650 | 913,325 | 832,081 | 423/423, 0 | `0` | true | `31.6194` (+0.000) |
| `mpox_500` (GTR) | **`-50 (pass)`** | **100.8** (**4.4×**) | `-1.3e-9` | **3,521** (−24%) | **213,077** (−77%) | 704,678 | 421/423, 2 | `5.0e-9` | true | `31.6194` (+0.000) |
| `ncov_500` (JC69) | `-750 (no_pass)` | 68.2 | `0` | 1,446 | 378,222 | 767,841 | 18/18, 0 | `0` | true | `46.2081` (+0.000) |
| `ncov_500` (JC69) | **`-50 (pass)`** | **58.1** (−15%) | `0` | **1,164** (−20%) | **216,421** (−43%) | **357,018** (−54%) | 18/18, 0 | `2.6e-10` | true | `46.2081` (+0.000) |
| `ebola_362` (JC69) | `-750 (no_pass)` | 66.1 | `0` | 1,031 | 319,771 | 241,254 | 9/9, 0 | `0` | true | `2.5956` (+0.000) |
| `ebola_362` (JC69) | **`-50 (pass)`** | **62.2** (−6%) | `0` | **914** (−11%) | **240,130** (−25%) | **109,913** (−54%) | 9/9, 0 | `5.8e-11` | true | `2.5956` (+0.000) |
| `ebola_362` (GTR) | `-750 (no_pass)` | 66.7 | `0` | 1,072 | 318,518 | 240,959 | 279/279, 0 | `0` | true | `11.1434` (+0.000) |
| `ebola_362` (GTR) | **`-50 (pass)`** | **62.7** (−6%) | `-7.3e-12` | **950** (−11%) | **238,785** (−25%) | **107,703** (−55%) | 279/279, 0 | `8.7e-11` | true | `11.1434` (+0.000) |
| `rsv_a_1000` (JC69) | `-750 (no_pass)` | 332.7 | `0` | 7,648 | 122,089 | 2,549,466 | 35/35, 0 | `0` | true | `19.5481` (+0.000) |
| `rsv_a_1000` (JC69) | **`-50 (pass)`** | **332.6** | `0` | **7,578** (−1%) | 113,249 | 2,482,303 | 35/35, 0 | `1.1e-9` | true | `19.5481` (+0.000) |
| `rsv_a_1000` (JC69) | `-35 (pass)` | 328.2 | `-2.9e-11` | 7,488 | 108,996 | 2,423,524 | 35/35, 0 | `2.2e-9` | false | `19.2489` (−0.299) |

**Decision**: Adopted `DEFAULT_SATURATION_GAP = -50.0` (with `EXACT_UNDERFLOW_GAP = -750.0` preserved when `fold.absolute == 0.0`) and enabled saturation clipping in both `backward.rs` and `forward.rs`. At `-50.0`, $\exp(-50) \approx 1.93 \times 10^{-22}$ keeps `1 + (K - 1) * exp(-50) == 1.0` bit-for-bit in `f64` even for 20-state amino acid alphabets, stays 14 orders of magnitude below `1e-8`, avoids the `-35` tie-break flip on RSV A, and cuts the `mpox_500` marginal pass **4.4×** (`415 ms → 95 ms`, **15.3× faster than Dec 30**) while cutting search time by **11–24%** on Ebola, SC2, and mpox (`mpox` now **4.3× faster** than Dec 30: `14.1 s → 3.28 s`).

---

## 5. Recommended Next Optimization Priorities

Given the post-Phase-B profile and the negative result on looser group folding, the highest-leverage **exact / zero-accuracy-loss** targets are:

1. **Fixed-size 4-state stack arithmetic in `rows_log_lh` and `fit_lengths` (`placement.rs`)**: Strongest candidate for RSV A (`fit` = 66.9% of search, 12.7M trial row evaluations) and also relevant to SC2 (`fit` = 20.9%) and mpox (`fit` = 11.2%); validate actual wall-time savings via alternating A/B benchmarks.
2. **Fixed-size 4-state evaluation & direct indexed lookup in `combine_messages` (`message.rs`, `sparse.rs`)**: `Evaluate` (15–16% on Ebola/SC2/mpox) + `Explicit` (7–14%) + `SharedProfiles::index` + `add_log` + `softmax` currently use `SmallVec<[f64; 4]>` with dynamic length loops and binary-search `SharedProfiles[state]` indexing per state per group. A specialized 4-state (`[f64; 4]`) inner kernel and direct 4-slot canonical indexing will speed up both marginal passes and SPR `division`/`narrow_product`/`attachment`.
3. **Eliminating redundant `range_contains` binary searches in `candidate_sites` (`vertex.rs`)**: `perf` puts `range_position`/`range_contains` at **6.4%** of total mpox cycles. Replacing repeated per-position binary searches over sorted `obs.ranges.non_char` / `no_data` with a single linear merge cursor over the sorted `CandidateSites` avoids millions of binary searches.
