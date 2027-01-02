# Adaptive Likelihood SPR Discovery: Empirical Evaluation (Steps 1–6)

> Report, 2027-01-02. Experimental branch `adaptive-lh-spr` (experimental commits `8e674f047` and `85f1a37ec`, branched from `profiled-parsimony` at `82ac392be`). Evaluates [kb/proposals/adaptive-likelihood-spr-discovery.md](../proposals/adaptive-likelihood-spr-discovery.md) across Steps 1–6.

> [!NOTE]
> **Consolidation Review Note (2027-01-02):** The experimental code (`spr_costs.rs`, `SprFilter`, and the Step 1–6 harness) remains on branch `adaptive-lh-spr` at commits `8e674f047` and `85f1a37ec` for reproduction and is intentionally kept off `sparse-spr` (which integrates the reviewed builder at `82ac392be` plus structural SPR cleanups). The raw measured tables below are preserved as recorded on `adaptive-lh-spr` with arithmetic and methodological corrections noted here:
>
> - **Corrected distance table total:** The listed rows sum to **1,760 sampled prune observations** (including repeated snapshots evaluated at different radii `R = 20` and `R = 40`), with **71 positive observations** and **339.27** summed reference gain — not 1,504 independent unique prunes.
> - **Qualified interpretations retained:**
>   1. *Radius 10 vs 20:* Count with radius 20 gave no additional final LH in the listed paired runs → keep radius 10 and defer directional indexing, while noting that the fixed-snapshot reference also filters and caps targets so gains beyond radius 10 remain possible.
>   2. *Profiled filters vs count ties:* Profiling often removes equal-count alternatives while the tested slack rarely admits another mutation → preserve count ties for marginal LH (the parsimony builder benefits from a tie-breaker because it lacks the later marginal LH evaluation).
>   3. *Shortlist, endpoint merge, and zero-arm shortcut:* These shortcuts usually lost little at zero count slack → retain them, noting that wider filters can displace useful candidates from the top three.
>   4. *Candidate floor (`min_keep = 4`):* Dengue recovered nearly all the observed floor benefit with count alone (`cnt_f4_r10`), whereas Lassa gained about 1,393 log units with pendant scoring plus a floor (`pend1_f4_r10`) at `2.35×` cost → keep the candidate floor as a separate follow-up question, noting that the count-only floor control (`cnt_f4_r10`) is missing on Lassa and the 10k regressions shown are for the combined pendant-plus-floor policy (`pend1_f4_r10`).
> - **Harness limitations flagged for future reuse:**
>   1. *Reference coverage under target caps:* Future reference evaluations must include every policy-fitted target in the tight reference even when target caps apply, and must report truncation, gains above reference, and positive policy results on apparently negative prunes.
>   2. *Stratum weighting:* Recompute stratum weights from final sample counts after filling leftover slots; existing weighted estimates (`W:...` in the Stage-by-Stage table) should be treated as qualified until rerun.
>   3. *Split-proxy accounting on missing data and rounding:* The experimental split proxy charges changes where the moved subtree has no data, and per-partition rounding can change the charge; this is a possible explanation for observed `ProfiledFull` losses pending a controlled comparison.
>   4. *Memory and default-path overhead:* Process-wide peak RSS (`VmHWM`) in the harness is cumulative across policies run in the same process; measure policies in separate processes before claiming memory equivalence, and compare against the pre-experiment implementation (`82ac392be`) before claiming zero default-path overhead.

## Executive Summary & Recommendation

**Recommendation: Keep the current production default (`radius = 10`, `slack = 0`, `shortlist = 3`, count-based filter) unchanged.**

1. **Step 3 Decision Gate (Distant Search `R > 10` & Steps 4–5): Keep `radius = 10` and Defer Directional Indexing.**
   Across **1,760 sampled prune observations** across the listed snapshots (including repeated snapshots at `R = 20` and `R = 40`, summing to `71` positive observations and `339.27` reference gain across `sim_artifact_hard`, `sc2_5100`, `mpox_2000`, `dengue_2000`, and `lassa_500`, with explicit non-starving outer budgets), **68/71 (95.8%)** positive observations had their reference best within distance `1–5`, **3/71 (4.2%)** within distance `6–10`, and **0/71 (0.0%)** at distance `11–40` (`0.00` distant-only gain under the capped reference — note that because the reference filters and caps targets, gains beyond 10 remain possible). End-to-end `optimize --spr` with `R = 20` (`count_r20`) recovered **`0.000` extra log-LH** in every listed paired run (`sim_hard101`, `ebola_362`, `mpox_2000`, `sc2_5100`) while costing **`+8.9%` to `+47.8%` more wall-clock time**. Shrinking to `R = 5` loses real moves (`-5.04` on `sc2_5100`, `-10.87` on `lassa_500`) for zero speedup. Per the proposal's gate, **Steps 4–5 (directional mutation-depth / 512-bit-sketch indexing and outer-search budgets) are deferred**.
2. **Profiled Mutation Filters (`ProfiledFull` & `ProfiledPendant`) Underperform on Low-Diversity Outbreaks.**
   In low-diversity viral trees (`sc2_5100`, `mpox_2000`, `ebola_362`, `sim_artifact_hard`, `ncov_10k`, `mpox_10k`), production `count_r10` already tests 4–58 equal-parsimony candidates per prune, and the marginal LH walk evaluates those count ties directly (unlike the parsimony builder, which lacks that later LH evaluation and benefits from a tie-breaker). Breaking count ties with `ProfiledFull` (`slack = 1.0 nat`) often removes equal-count ML winners while rarely admitting an extra mutation (and the experimental split proxy also charges changes where the moved subtree has no data and is sensitive to per-partition rounding, pending controlled comparison), causing reproducible end-to-end LH regressions on `ncov_10k` (`-76.47`, `93.3%` of baseline gain), `mpox_10k` (`-57.85`, `94.3%`), `sc2_5100/unif/whole` (`-20.21`, `96.4%`), `sc2_5100/dir_md/cod_hyp` (`-14.80`, `93.0%`), `mpox_2000/unif` (`-3.66`), and `lassa_500` (`-271.45`, `92.3%`), while also running `+2%` to `+9%` slower on most full runs due to the extra cost-walk pass.
3. **Follow-Up Question: Candidate Floor (`min_keep = 4`) on Divergent Trees.**
   On **highly divergent / saturated datasets** (`dengue_2000`, `lassa_500`), where branches carry tens to hundreds of substitutions, `count_r10` collapses to only **`1.9–3.1` candidates per prune** (almost zero parsimony ties) and gets trapped below the ML optimum because ML-improving moves carry extra parsimony mutations. Enforcing a minimum local candidate floor (`min_keep = 4`) recovered substantial gain in the paired runs:
   - `lassa_500/unif/whole`: `pend1_f4_r10` recovers **`+4,939.86`** vs `count_r10` **`+3,547.30`** (**`+1,392.56` log-LH, `+39.3%` more total gain**, at `2.35×` time); note that the count-only floor control (`cnt_f4_r10`) was **not run on Lassa**.
   - `dengue_2000/unif/codon`: `pend1_f4_r10` recovers **`+291.57`** (**`+98.97` log-LH, `+51.4%` more gain**), and `cnt_f4_r10` recovers **`+290.84`** (**`+98.23`**), at `1.73×` time.
   - `dengue_2000/dir_md/cod_hyp`: `pend1_f4_r10` recovers **`+269.20`** (**`+98.75`, `+57.9%` more gain**), and `cnt_f4_r10` recovers **`+267.89`** (**`+97.44`**), at `2.15×` time.
   - On Dengue, `cnt_f4_r10` recovered nearly all of the observed floor benefit with count alone (`+98.23` vs `+98.97` and `+97.44` vs `+98.75`).
   - Meanwhile, the combined pendant-plus-floor policy (`pend1_f4_r10`) regressed on the large low-diversity confirmation trees (`ncov_10k`: `-41.35` LH, `+6.0%` time; `mpox_10k`: `-31.50` LH, `+8.6%` time; `sc2_5100/dir_md/cod_hyp`: `-5.59` LH, where `cnt_f4_r10` was `-5.34` LH). The candidate floor is therefore kept as an open follow-up question rather than integrated onto `sparse-spr`.

---

## Experimental Setup & Inputs

All measurements ran sequentially (`--test-threads=1`, no concurrent CPU competition) on Linux (8 threads, 32 GB RAM) using the release build of `treetime`. Starting trees were built once per snapshot via `native-parsimony` (`uniform`, `directed`, `directed_hyper`, or `directed_hyper_mindev`) and settled with `optimize` (`max_iter = 10, dp = 1e-4, Brent, IndelPolicy::Exclude, PartitionRates::Estimate`). Every Step 6 policy started from the exact same settled `(graph, branch_lengths, partitions)` and was rescored at the end with identical `spr = None` settings.

| Dataset | Taxa (`n`) | Sites (`L`) | Regime | SHA-256 (first 12 hex) |
|---|---|---|---|---|
| `ebola_362` (`data/ebola/362/aln.fasta.xz`) | 362 | 19,006 | Low-diversity outbreak + missingness | `4e126b900396` |
| `sim_artifact_hard` (`seed_{101,202,303}`) | 500 | 12,000 | Simulated codon (0.5/0.2/2.3×) + 80 artifact sites (100×) | deterministic Python generator |
| `mpox_2000` (`data/mpox/clade-ii/2000/aln.fasta.xz`) | 1,989 | 197,209 | Low-diversity + 184× APOBEC/hypervariable + huge polytomies | `e9acbc512a0e` |
| `sc2_5100` (`data/sc2/5100/aln.fasta.xz`) | 5,100 | 29,903 | Low-diversity outbreak + 32–34× hypervariable + polytomies | `bf4fee1ad7ce` |
| `dengue_2000` (`data/dengue/2000/aln.fasta.xz`) | 1,954 | 10,723 | Moderate-high divergence, 4–5 codon+hyper partitions | `83a1efbca97e` |
| `lassa_500` (`data/lassa/L/500/aln.fasta.xz`) | 414 | 10,402 | High divergence / saturated branches (~80k mutations) | `faa0d4603d44` |
| `ncov_10k` (`.out/bench-large/ncov/subsets/10000.fasta`) | 10,000 | 29,903 | Confirmation: large low-diversity outbreak | `11c9385873be` |
| `mpox_10k` (`.out/bench-large/mpox/subsets/10000.fasta`) | 10,000 | 197,209 | Confirmation: large genome + polytomies | `0e07db00ffc4` |

### Correctness Verification (Unit Tests)
- `spr_costs::tests` (3 tests): verifies GTR instantaneous rate orientation (`mu * pi[to] * W[[to, from]]`) against finite-difference `dP/dt|_{t=0}`, exact time-unit invariance, non-negative concave `split_cost(m, s) >= 0`, and exact agreement of sparse `ProfiledAttachment` against an explicit full-sequence oracle in both upward and downward traversal directions.
- `test_spr_discovery` (2 tests): tiny multi-partition fixture (binary root, polytomy, reversion, zero edge, 15× interleaved asymmetric partitions, gap, ambiguity, identical siblings) verified against the dense marginal-LH oracle (`<1e-7`) and production `Placements::fitted_with` / `fitted_with_filter` (`<1e-12`).
- `test_spr_refinement` (12 tests): all existing end-to-end SPR refinement tests pass unchanged.

---

## Step 1 & Step 3b: Loss Attribution and Distance Distribution

Stratified prunes (`(is_leaf, parent_is_polytomy, mut_bucket)`) were evaluated against tight reference fits (`rounds = 10, tol = 1e-4, zero_arms = false`) covering `R <= 20` or `R <= 40` with explicit 50/50 local/outer reference budgets so large `R <= 10` polytomies cannot starve `R > 10` targets.

### Distance Breakdown of Reference Best Targets (`g* > 0.001`)

*Note: Rows below include repeated snapshots evaluated at both `R = 20` and `R = 40` (`sc2_5100/unif/cod_hyp`, `mpox_2000/unif/whl_hyp`), so the summed total represents **1,760 sampled prune observations** (not independent unique prunes). Because the reference also filters and caps targets, gains beyond radius 10 remain possible.*

| Snapshot | Ref `R` | Sampled Obs. | Pos Obs. | `sum g*` | `1–5` | `6–10` | `11–20` | `21–40` | Distant-only Gain (`R>10`) |
|---|---|---|---|---|---|---|---|---|---|
| `sim_hard101/unif/cod_hyp` | 40 | 256 | 7 | 22.77 | 7 (`22.77`) | 0 | **0** | **0** | **0.00** |
| `sim_hard101/dir_md/cod_hyp` | 40 | 256 | 0 | 0.00 | 0 | 0 | **0** | **0** | **0.00** |
| `sc2_5100/unif/cod_hyp` | 20 | 256 | 14 | 37.03 | 13 (`31.99`) | 1 (`5.04`) | **0** | — | **0.00** |
| `sc2_5100/unif/cod_hyp` | 40 | 64 | 5 | 11.74 | 5 (`11.74`) | 0 | **0** | **0** | **0.00** |
| `sc2_5100/dir_md/cod_hyp` | 20 | 256 | 6 | 19.07 | 6 (`19.07`) | 0 | **0** | — | **0.00** |
| `mpox_2000/unif/whl_hyp` | 20 | 256 | 12 | 30.21 | 12 (`30.21`) | 0 | **0** | — | **0.00** |
| `mpox_2000/unif/whl_hyp` | 40 | 64 | 2 | 1.78 | 2 (`1.78`) | 0 | **0** | **0** | **0.00** |
| `dengue_2000/unif/codon` | 20 | 256 | 10 | 10.93 | 10 (`10.93`) | 0 | **0** | — | **0.00** |
| `lassa_500/unif/whole` | 20 | 64 | 7 | 133.33 | 5 (`115.33`) | 2 (`18.00`) | **0** | — | **0.00** |
| `lassa_500/dir/whole` | 20 | 32 | 8 | 72.41 | 8 (`72.41`) | 0 | **0** | — | **0.00** |
| **Total (sampled observations)** | — | **1,760** | **71** | **339.27** | **68 (95.8%)** | **3 (4.2%)** | **0 (0.0%)** | **0 (0.0%)** | **0.00 (0.0%)** |

### Stage-by-Stage Loss Attribution (Production Baseline `Count(0), R=10`)

| Snapshot (`pos`, `sum g*`) | 1. `R<=10` Oracle | 2. `+ Count(0)` | 3. `+ Top-3 Shortlist` | 4. `+ Merge` | 5. `+ Fit Shortcut` | Mean Cands (Unprod Edges) |
|---|---|---|---|---|---|---|
| `sim_hard101/unif/cod_hyp` (7, 22.77) | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 3.9 (4.4) |
| `sc2_5100/unif/cod_hyp` (14, 37.03) | 100.0% | 90.4% (W:99.7%) | 90.2% | 90.1% | 90.1% | 8.9 (9.0) |
| `sc2_5100/dir_md/cod_hyp` (6, 19.07) | 100.0% | 100.0% | 100.0% | 100.0% | 100.0% | 10.8 (11.2) |
| `mpox_2000/unif/whl_hyp` (12, 30.21) | 100.0% | 93.4% (W:96.8%) | 92.9% | 92.9% | 92.9% | 44.4 (41.2) |
| `dengue_2000/unif/codon` (10, 10.93) | 100.0% | 81.5% (W:95.8%) | 81.5% | 81.5% | 81.5% | 3.1 (3.6) |
| `lassa_500/unif/whole` (7, 133.33) | 100.0% | 59.0% (W:97.5%) | 59.0% | 59.0% | 59.0% | 1.9 (2.8) |

**Key takeaway:** Under the capped reference, almost all baseline loss occurs at **Stage 2 (the `+Count(0)` mutation filter)** — not at endpoint merge or the zero-arm fit shortcut. Top-3 shortlist loss is small (`0.0%–0.5%`) at zero count slack, *unless* wider filters flood the candidate pool (`Count(slack=1)` on `sc2_5100/dir_md/cod_hyp` drops recall from `100.0%` to `66.4%`, missing `+6.41` via shortlist displacement). *Qualification: weighted figures (`W:...`) used pre-backfill stratum sizes rather than recomputing weights from final sample counts after filling leftover slots, and must be qualified until rerun.*

---

## Step 2 & Step 3a: Fixed-Snapshot Filter Variants & Slack Calibration (`R = 10`)

Values show unweighted gain recall `sum g(S) / sum g*`, mean candidates scored per prune, and warm-cache end-to-end scoring+fitting time over the sampled prunes (excluding the parsimony walk).

| Snapshot | `A: Count(0)` | `B: Pend(0)` | `C: Prof(0)` | `Prof(1.0 nat)` | `Pend(2.0 nat)` | `D: Union A+C` | `E1: Count(1)` | `Pend(1.0)+flr6` |
|---|---|---|---|---|---|---|---|---|
| `sim_hard101/unif` (256) | **100.0%** (3.9, 185ms) | 89.4% (3.5, 168ms) | 89.4% (3.5, 162ms) | 89.4% (3.6, 157ms) | **100.0%** (3.7, 160ms) | 100.0% (3.9, 174ms) | 100.0% (7.3, 233ms) | **100.0%** (6.2, 229ms) |
| `sc2_5100/unif/cod_hyp` (256) | 90.1% (8.9, 1072ms) | 76.3% (7.8, 969ms) | 83.6% (7.3, 860ms) | **90.4%** (7.8, 923ms) | 90.1% (8.2, 1029ms) | 90.1% (8.9, 1062ms) | 97.8% (23.7, 1876ms) | 90.1% (10.2, 1243ms) |
| `sc2_5100/dir_md/cod_hyp` (256) | **100.0%** (10.8, 1080ms) | **100.0%** (9.0, 963ms) | 98.8% (8.9, 885ms) | **100.0%** (9.1, 924ms) | **100.0%** (10.2, 1050ms) | 100.0% (10.8, 1062ms) | **66.4%** (27.4, 1965ms) | **100.0%** (11.2, 1196ms) |
| `mpox_2000/unif/whl_hyp` (256) | 92.9% (44.4, 787ms) | 92.9% (40.5, 751ms) | 92.7% (41.1, 721ms) | 92.7% (41.2, 737ms) | 92.9% (42.1, 761ms) | 92.9% (44.4, 772ms) | 99.5% (117.5, 1825ms) | **99.5%** (43.5, 827ms) |
| `dengue_2000/unif/codon` (256) | 81.5% (3.1, 917ms) | 81.3% (3.0, 874ms) | 81.5% (2.9, 782ms) | 81.5% (3.0, 884ms) | 81.5% (3.0, 923ms) | 81.5% (3.1, 956ms) | 100.0% (4.4, 1076ms) | **100.0%** (6.1, 1664ms) |
| `lassa_500/unif/whole` (64) | 59.0% (1.9, 10.85s) | 32.0% (1.7, 9.04s) | 35.1% (1.4, 7.46s) | 35.1% (1.5, 7.71s) | 47.7% (1.8, 9.78s) | 59.0% (2.0, 11.62s) | 59.0% (2.0, 11.40s) | **98.8%** (6.0, 23.37s) |

**Why profiled slack (`0.5–4.0 nats`) never recovers `+1`-count misses:**
On a 10–197 kb viral genome, the concave branch term adds `B(k+1) - B(k) ≈ 8–13` proxy nats for a single extra mutation (measured `d_prof = +7.69` to `+14.88` nats on every missed `+1`-count move in `sc2_5100`, `mpox_2000`, and `dengue_2000`). Consequently, `Profiled(0..4 nats)` acts almost exclusively as a tie-breaker *inside* `Count(0)` (explaining why `Union A + C` recovered `0.00` extra gain across all 1,760 sampled prune observations). On divergent trees (`lassa_500`), the concave edge-split term `B(s)+B(m-s)-B(m) ≈ m ln 2` penalizes splitting long branches by tens to hundreds of nats, collapsing `ProfiledFull` recall from `59.0%` to `35.1%`. In addition, the experimental split proxy charges changes where the moved subtree has no data and per-partition rounding can alter the charge — a possible additional source of loss pending a controlled comparison.

---

## Step 6: End-to-End Paired `optimize --spr` Benchmarks

All policies ran from identical settled starting trees with standardized final rescoring (`spr = None`).

### 1. Low-Diversity Outbreaks & Confirmation Datasets (Primary Target Regime)

| Dataset (Builder / Layout / Cycles) | `count_r10` (Baseline) | `count_r20` | `prof1_r10` | `pend1_f4_r10` | `cnt_f4_r10` |
|---|---|---|---|---|---|
| `ebola_362` (unif/whole, 3× med) | **+11.08** (4.45s, 6m) | +11.08 (4.52s) | +11.08 (4.45s, 6m) | +11.08 (4.85s, 6m) | +11.08 (4.58s, 6m) |
| `ebola_362` (dir/whole) | **0.00** (1.27s, 0m) | 0.00 (1.33s) | 0.00 (1.32s, 0m) | 0.00 (1.43s, 0m) | 0.00 (1.36s, 0m) |
| `sim_hard101` (unif/cod_hyp, 3× med) | **+28.17** (16.38s, F1 .757) | +28.17 (17.38s) | +28.17 (16.51s, F1 .761) | +28.17 (17.42s, F1 .757) | +28.17 (16.93s, F1 .757) |
| `sim_hard101` (dir_md/cod_hyp) | **+3.25** (11.98s, F1 .765) | +3.25 (13.08s) | +3.25 (12.53s, F1 .765) | +3.25 (13.47s, F1 .765) | +3.25 (12.85s, F1 .765) |
| `sim_hard202` (unif/cod_hyp) | **+18.90** (13.55s, F1 .712) | — | +18.90 (13.83s, F1 .712) | +18.90 (14.35s, F1 .712) | +18.90 (13.91s, F1 .712) |
| `sim_hard202` (dir_md/cod_hyp) | **+1.58** (6.10s, F1 .709) | — | +1.58 (6.44s, F1 .709) | +1.58 (6.71s, F1 .709) | +1.58 (6.50s, F1 .709) |
| `sim_hard303` (unif/cod_hyp) | **+27.23** (9.00s, F1 .760) | — | +27.23 (9.05s, F1 .760) | +27.23 (9.54s, F1 .760) | +27.23 (9.20s, F1 .760) |
| `sim_hard303` (dir_md/cod_hyp) | **+0.07** (9.51s, F1 .753) | — | +0.04 (10.07s, F1 .754) | +0.04 (10.16s, F1 .754) | +0.04 (10.09s, F1 .754) |
| `mpox_2000` (unif/whl_hyp, 1T) | **+116.95** (216.4s, 72m) | +116.95 (238.2s) | +113.29 (223.4s, `-3.66`) | +116.95 (229.1s, 69m) | — |
| `mpox_2000` (dir_hyp/whl_hyp) | **+40.79** (195.9s, 39m) | +40.79 (213.4s) | +40.18 (200.7s, `-0.62`) | +40.79 (208.4s, 38m) | +40.79 (198.6s, 38m) |
| `sc2_5100` (unif/whole) | **+564.86** (350.6s, 315m) | +564.86 (518.3s, `+48%`) | +544.64 (309.7s, **`-20.21`**) | +559.53 (333.3s, `-5.33`) | +562.17 (308.8s, `-2.68`) |
| `sc2_5100` (unif/cod_hyp) | +576.34 (1006.8s, 313m) | — | +580.40 (1038.0s, `+4.06`) | **+591.75** (1077.5s, **`+15.41`**) | +589.77 (1048.1s, `+13.43`) |
| `sc2_5100` (dir_md/cod_hyp) | **+212.71** (832.1s, 155m) | — | +197.92 (756.9s, **`-14.80`**) | +207.13 (808.1s, `-5.59`) | +207.37 (962.9s, `-5.34`) |
| **`ncov_10k`** (unif/whole, 2 cyc, conf.) | **+1139.66** (780.5s, 508m) | — | +1063.19 (818.6s, **`-76.47`**) | +1098.30 (827.1s, **`-41.35`**) | — |
| **`mpox_10k`** (unif/whole, 2 cyc, conf.) | **+1006.30** (1427.0s, 350m) | — | +948.46 (1554.1s, **`-57.85`**) | +974.81 (1550.1s, **`-31.50`**) | — |

### 2. Divergent / Saturated Datasets

| Dataset (Builder / Layout / Cycles) | `count_r10` (Baseline) | `prof1_r10` | `pend1_f4_r10` | `cnt_f4_r10` | Peak RSS |
|---|---|---|---|---|---|
| `dengue_2000` (unif/codon, 5 cyc) | +192.60 (330.5s, 77m) | +188.78 (249.4s, `-3.82`) | **+291.57** (572.0s, **`+98.97`**) | +290.84 (569.6s, `+98.23`) | 952 MB |
| `dengue_2000` (dir_md/cod_hyp, 5 cyc) | +170.44 (268.3s, 35m) | +267.64 (396.2s, `+97.20`) | **+269.20** (584.4s, **`+98.75`**) | +267.89 (576.3s, `+97.44`) | 1,220 MB |
| `lassa_500` (unif/whole, 5 cyc) | +3547.30 (1359.7s, 111m) | +3275.85 (1052.0s, **`-271.45`**) | **+4939.86** (3199.5s, **`+1392.56`**) | — | 804 MB |

*Memory measurement qualification:* The Peak RSS figures above (`VmHWM`, e.g., `1,015 MB` on `ncov_10k`, `2,800 MB` on `mpox_10k`) were recorded cumulatively across policies executed inside one test process; separate-process measurements are required before claiming memory equivalence across policies. Clean 3× timing repeats on `ebola_362` (`4.39–4.45s`) and `sim_hard101` (`16.25–16.49s`) showed `<1%` wall-clock variance.

---

## Decision Against Engineering Targets & Next Ideas

| Criterion | `count_r10` (Default) | `count_r20` | `prof1_r10` | `pend1_f4_r10` | `cnt_f4_r10` |
|---|---|---|---|---|---|
| `>=99%` baseline gain on all datasets | Reference | Yes (100%) | **No** (92.3%–96.4% on `lassa`, `ncov_10k`, `mpox_10k`, `sc2`) | **No** (96.4%–97.4% on `ncov_10k`, `mpox_10k`, `sc2/dir`) | **No** (97.5% on `sc2/dir`; not run on `lassa`, `10k`) |
| `>=10%` faster at matched LH | Reference | **No** (`+9%` to `+48%` slower) | **No** (loses LH where faster; slower on 10k) | **No** (`+5%` to `+135%` slower) | **No** (`+4%` to `+115%` slower) |
| `>=20%` missed-gain recovery at matched time | Reference | **No** (`0.00` extra gain) | **No** | Only on divergent trees (`dengue`/`lassa`), at `1.7–2.4×` time | Only on divergent trees (`dengue`), at `1.7–2.1×` time |

### Experimental Code Provenance & Follow-Up Scope
1. **Experimental branch (`adaptive-lh-spr` at `8e674f047` and `85f1a37ec`):** Retains `spr_costs.rs` (`FittedSprCosts`, `ProfiledAttachment`), `SprFilter` (`Count`, `ProfiledPendant`, `ProfiledFull`, `CountWithFloor`), and the Step 1–6 measurement harness as an archived experimental reference kept off `sparse-spr`. (Note: comparing default-path overhead requires measuring against the pre-experiment implementation at `82ac392be` rather than solely against `SprFilter::Count` on the experimental branch.)
2. **Production branch (`sparse-spr`):** Keeps the existing count-based search (`radius = 10`, `slack = 0`, `shortlist = 3`, endpoint merge, zero-arm shortcut) without the runtime filter enum, larger candidate records, or experimental harness.
3. **Follow-up investigation (separate from consolidation):** Evaluating a count-only candidate floor control on Lassa, testing a divergence-gated candidate floor in separate-process benchmarks, and fixing the four harness limitations noted above belong to a dedicated follow-up investigation.
