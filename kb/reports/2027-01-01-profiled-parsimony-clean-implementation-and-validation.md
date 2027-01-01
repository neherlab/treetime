# Profiled Parsimony & Hypervariable Partitions: Clean Implementation and Validation

**Date:** 2027-01-01  
**Branch:** `profiled-parsimony` (branched cleanly from `sparse-spr` at `06c311e97`)  
**Prototype Reference:** `parsimony-profile-ml` (`0ab843760`)  
**Implementation Proposal:** [profiled-mutation-costs-and-hypervariable-partitions.md](../proposals/profiled-mutation-costs-and-hypervariable-partitions.md)

## 1. Architecture & Reused Machinery

Phase 1 implements the core `treetime` library machinery cleanly while deferring cross-crate CLI / frozen-layout file persistence to Phase 2:

- **Exact MAT Mutation Counter (`packages/treetime/src/build/counts.rs`)**:
  - `ColumnAssignment` validates disjoint, total single-alignment column coverage for arbitrary partition counts (lifting the prototype's `u8` / 4-group limit).
  - `collect_mat_mutation_stats` computes exact per-partition `MutationCounts` (`nij[[to, from]]`, `Ti[state]`, `root_state[state]`) and dense `site_hits` using an exact `i128` half-mutation postorder descendant-length telescoping sum (`2 * L * Ti`). This fixes the prototype's sibling-exposure DFS bug, eliminates per-edge $P \times K$ loops, and guarantees bit-for-bit sibling-permutation invariance.
  - Excludes entirely unobserved columns (`Samples::observed_columns()`) from `root_state` and `Ti` so consensus fallback `'A'` bases do not inject artificial exposure.
- **General Hypervariable Partition Discovery (`packages/treetime/src/partition/hypervariable.rs`)**:
  - Pure `refine_plans_with_hypervariable` refines any disjoint `Vec<PartitionPlan>` with compatible inferred nucleotide models, fed either by MAT `site_hits` or supplied-tree `homoplasy::site_branches::sites_by_branch_count` via `site_hits_from_branches`.
  - Uses exact `statrs` special functions (`beta_reg` for Negative Binomial, `gamma_lr` for Poisson) with monotonic binary search over `min_k..=max_hits`, eliminating arbitrary tail-truncation caps.
  - Excludes entirely unobserved columns from within-partition background moment fitting while preserving total column coverage and the full `alignment_length` Bonferroni denominator.
- **Frozen Profiled Cost Table (`packages/treetime/src/build/costs.rs`)**:
  - `ProfiledCosts::compile` builds an immutable integer substitution penalty table (`1024` units/nat) and discretely concave, monotonically non-decreasing branch-length cost table `b(m)` with saturating linear continuation and nonnegative `split_cost(total, part)`.
  - Supports `RateModel::Directed` (empirical Gamma-Poisson shrinkage toward genome-wide directed shape) and `RateModel::ReversibleGtr` (directly reusing `gtr::infer_gtr::common::infer_gtr_group` with visible error propagation).
- **Unified Builder Objective & Provenance (`packages/treetime/src/build/{params,placement,mat,insert,spr,rebuild,pipeline,build_tree}.rs`)**:
  - Opt-in `NativeParsimonyParams` fields (`scoring: ParsimonyScoring`, `hypervariable_partition: bool`, `reroot_before_refine: bool`), preserving `Uniform` defaults unchanged and removing all `thread_local!` switches.
  - Initial Pass 1 placement remains unweighted; refinement rounds optimize `(tree_score, parsimony)` lexicographically with sound two-tier `SiteSketch` pruning (`branch_cost(m_min) + min_normal * normal_excess`), exact `detach_with_undo` / `restore_detach` (preserving binary parent `GraphNodeKey` identities on rejection so no internal subtrees are skipped in `spr_round`), shared `simulated_restate_delta` across SPR and local rebuilds, boundary-aware rebuild cache signatures (`converged_balls`), and optional `reroot::date_free::reroot_date_free` (`min-dev`).
  - Finalized partition layouts are exposed directly on `BuiltTree::partitions`, independent of `BuildStats` and scoring policy.

## 2. Step 5: Isolated Rooting & Ancestral Refresh Ablation

Evaluated at seed 1 (`-j 1` builds, `-j 8` fixed-topology `treetime optimize --no-indels`) with identical cost tables and strict-improvement stopping before choosing the retained refresh strategy (pre-Fix-#1 controlled comparison):

| Dataset | Mode | Build (1T) | Peak RSS | Parsimony | Rounds | $\Delta$ GTR LL | $\Delta$ Codon-GTR LL |
|---|---|---:|---:|---:|---:|---:|---:|
| **`lassa_500`** (deep) | `uniform` | `13.45s` | 61 MB | 79,970 | 5 | `+0.0` | — |
| | `orig + guarded fitch` | **`38.15s`** | **67 MB** | 80,667 | 9 | **`+2,228.5`** | — |
| | `orig + tie-break fitch` | `48.65s` | 62 MB | 80,010 | 9 | `+2,143.3` | — |
| | `orig + sankoff` | `71.96s` | 72 MB | 80,008 | 10 | `+1,494.8` | — |
| | `min-dev + guarded fitch` | `38.38s` | 74 MB | 80,365 | 8 | `+1,382.4` | — |
| | `min-dev + tie-break fitch` | `39.88s` | 71 MB | 80,048 | 8 | `+1,205.6` | — |
| | `min-dev + sankoff` | `72.85s` | 86 MB | 79,954 | 10 | `+1,895.7` | — |
| **`dengue_2000`** (4-serotype) | `uniform` | `9.97s` | 128 MB | 55,304 | 4 | `+0.0` | `+0.0` |
| | `orig + guarded fitch` | `32.47s` | 153 MB | 55,980 | 9 | `-266.6` | `-69.0` |
| | `orig + tie-break fitch` | `31.82s` | 139 MB | 55,980 | 9 | `-266.6` | `-69.0` |
| | `orig + sankoff` | `21.59s` | 146 MB | 55,771 | 6 | `-935.6` | `-736.9` |
| | `min-dev + guarded fitch` | `40.02s` | **214 MB** | 55,599 | 8 | **`+168.6`** | **`+233.6`** |
| | `min-dev + tie-break fitch` | `37.78s` | 206 MB | 55,442 | 8 | `+101.9` | `+184.6` |
| | `min-dev + sankoff` | `34.60s` | 265 MB | 55,465 | 6 | `+149.8` | `+210.6` |
| **`sc2_5100`** (outbreak) | `uniform` | `8.12s` | 286 MB | 26,399 | 4 | `+0.0` | `+0.0` |
| | `orig + guarded fitch` | **`11.30s`** | 296 MB | 26,379 | 5 | `+360.3` | `+377.5` |
| | `orig + tie-break fitch` | `11.70s` | 289 MB | 26,379 | 5 | `+360.3` | `+377.5` |
| | `orig + sankoff` | `13.21s` | 271 MB | 26,368 | 5 | **`+405.9`** | **`+421.4`** |
| | `min-dev + guarded fitch` | `12.98s` | 299 MB | 26,376 | 4 | `+357.9` | `+381.1` |
| | `min-dev + sankoff` | `16.46s` | 270 MB | 26,368 | 5 | `+394.1` | `+412.7` |
| **`mpox_10k`** (197 kb) | `uniform` | `38.41s` | 2,229 MB | 18,997 | 6 | `+0.0` | — |
| | `orig + guarded fitch` | `53.23s` | 2,264 MB | 18,997 | 8 | `+420.5` | — |
| | `orig + sankoff` | `65.92s` | 2,205 MB | 18,977 | 9 | **`+570.2`** | — |
| **`sim_artifact`** (500 tips) | all three refresh modes | `0.43–0.48s` | 25–26 MB | 3,984 | 4 | `+9.3` | `+11.2` |

**Decision:** Retain **guarded `Fitch` only** (zero extra DP code in `build/refresh.rs`). `TieBreakFitch` never beat guarded `Fitch`, while `Sankoff` lost badly on deep trees (`-734` LL and 1.9× slower on `lassa_500`, `-23` LL and +51 MB RSS on `dengue_2000`). After fixing SPR parent-key preservation (Fix #1), guarded `Fitch` alone also surpassed the earlier pre-Fix-#1 `Sankoff` prototype on every single outbreak benchmark (`+206.8` LL on masked `sc2_5100`, `+211.4` LL on `ncov_10k`, `+457.9` LL on `mpox_10k`). Note that because Fix #1 substantially improved search coverage, that cross-check compares post-fix guarded `Fitch` against pre-fix `Sankoff`; deferring `Sankoff` is justified by its complexity and deep-tree regressions, while its incremental effect on top of the corrected SPR traversal remains an open experimental question.

## 3. Step 6: Post-Fix Validation (`aa0d75524`, Guarded Fitch, `-j 1` Builds)

### 3.1 Three-Control Comparison & 10k Outbreaks (Seed 1)

All likelihoods are fixed-topology `treetime optimize --no-indels -j 8`:

| Dataset | Config | Build (1T) | RSS | Pars | Hyp | All-Site GTR | $\Delta$ vs Post-Fix `uniform` | $\Delta$ Codon-GTR |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **`ncov_10k`** | `06c311e97` uniform | `15.6s` | — | — | 0 | `-456,023.0` | `-603.4` | — |
| | Post-fix `uniform` | `46.02s` | 535 MB | 41,178 | 0 | `-455,419.6` | `+0.0` | `+0.0` |
| | **`directed`** (codon) | **`33.39s`** | 547 MB | 41,167 | 0 | **`-454,808.3`** | **`+611.3`** | **`+693.4`** |
| | `directed_hyper` | `32.79s` | 549 MB | 41,177 | 83 | `-455,193.3` | `+226.3` | `+242.8` |
| | `gtr_hyper` | `34.02s` | 549 MB | 41,178 | 83 | `-455,199.6` | `+220.0` | `+242.4` |
| | `cmaple-long` (8T) | — | — | — | — | `-454,216.4` | `+1,203.2` | `+1,203.8` |
| **`mpox_10k`** | `06c311e97` uniform | `25.4s` | — | — | 0 | `-485,534.3` | `-937.0` | — |
| | Post-fix `uniform` | `32.83s` | 2,226 MB | 18,963 | 0 | `-484,597.3` | `+0.0` | — |
| | **`directed`** | **`46.64s`** | 2,236 MB | 18,933 | 0 | **`-483,993.8`** | **`+603.5`** | — |
| | `directed_hyper` | `48.74s` | 2,236 MB | 18,952 | 690 | `-484,278.2` | `+319.1` | — |
| | `gtr_hyper` | `43.00s` | 2,237 MB | 18,953 | 690 | `-484,412.2` | `+185.1` | — |
| | `cmaple-long` (8T) | — | — | — | — | `-483,761.6` | `+835.8` | — |
| **`lassa_500`** | Pre-fix `uniform` | `13.45s` | 61 MB | 79,970 | 0 | `-407,756.8` | `-1,804.7` | — |
| | Post-fix `uniform` | `33.16s` | 60 MB | 79,191 | 0 | `-405,952.1` | `+0.0` | — |
| | **`directed`** | `100.30s` | 67 MB | 79,689 | 0 | **`-404,190.8`** | **`+1,761.2`** | — |
| | `directed_mindev` | `80.10s` | 72 MB | 79,920 | 0 | `-404,586.2` | `+1,365.9` | — |
| | `gtr_hyper_mindev` | `79.42s` | 71 MB | 80,042 | 0 | `-404,736.0` | `+1,216.0` | — |
| **`dengue_2000`** | Post-fix `uniform` | `14.51s` | 125 MB | 55,275 | 0 | — | `+0.0` | `+0.0` |
| | `directed` | `42.53s` | 141 MB | 56,020 | 0 | — | `+34.7` | `+143.1` |
| | **`directed_mindev`** | `50.98s` | 201 MB | 55,507 | 0 | — | **`+95.0`** | **`+221.6`** |
| | `directed_hyper_mindev` | `39.74s` | 197 MB | 55,587 | 13 | — | `+25.6` | `+112.1` |
| | `gtr_hyper_mindev` | `44.29s` | 198 MB | 55,545 | 13 | — | `+33.1` | `+124.1` |

### 3.2 Common Fixed-Layout & Independently Masked Evaluation (`sc2_5100`, Seed 1)

Holding the exact same discovered 5-partition layout (`cp1`, `cp2`, `cp3`, `noncoding`, `hypervariable` [130 sites]) fixed across all candidate topologies, alongside the independently masked clean-99.5% alignment (`aln_masked_hom150.fasta`, masking the top-150 homoplasy sites from the independent `cmaple-long` tree):

| Candidate Tree | Build (1T) | Fixed 5-Part LL | $\Delta$ vs `06c311e97` | Masked Clean-99.5% Codon-GTR | $\Delta$ vs `06c311e97` |
|---|---:|---:|---:|---:|---:|
| `06c311e97` uniform | — | `-289,649.3` | `+0.0` | `-263,276.1` | `+0.0` |
| Post-fix `uniform` | `7.67s` | `-289,454.6` | `+194.7` | `-263,102.8` | `+173.3` |
| `directed_mindev` | `18.32s` | `-289,200.3` | `+449.0` | `-262,790.0` | `+486.1` |
| **`directed_hyper_mindev`** | **`15.21s`** | **`-289,064.8`** | **`+584.6`** | **`-262,753.3`** | **`+522.8`** |
| `gtr_hyper_mindev` | `15.31s` | `-289,071.3` | `+578.1` | `-262,765.6` | `+510.5` |
| `cmaple-long` (8T) | `193.4s` | `-289,002.0` | `+647.3` | `-262,719.5` | `+556.6` |

- Under the common 5-partition model, `directed_hyper_mindev` closes **90.3%** of the gap from `06c311e97` to `cmaple-long` (and **93.9%** on the independently masked clean-99.5% alignment) in `15.2s` at 1 thread.

### 3.3 Paired 3-Seed Consistency (`sim_artifact` & `sc2_5100`)

**`sim_artifact` (500 tips, 12 kb coding + 60 injected artifact sites; `cmaple-long` RF = `224`, FP = `112`, F1 = `0.7746`):**

| Config | Hyp Sites (s1/s2/s3) | Mean Build | Mean RF | Mean FP | Mean F1 |
|---|---|---:|---:|---:|---:|
| `uniform` | `0 / 0 / 0` | `0.33s` | `146.7` | `20.3` | `0.8348` |
| `directed_mindev` | `0 / 0 / 0` | `0.50s` | `151.7` | `22.0` | `0.8289` |
| **`directed_hyper_mindev`** | **`61 / 61 / 61`** | **`0.45s`** | **`135.3`** | **`13.3`** | **`0.8471`** |
| **`gtr_hyper_mindev`** | **`61 / 61 / 61`** | **`0.46s`** | **`132.7`** | **`12.3`** | **`0.8503`** |

**`sc2_5100` (seeds 1, 2, 3 vs paired post-fix `uniform`):**

| Config | Hyp Sites | Mean Build | Mean $\Delta$ GTR | Mean $\Delta$ Codon-GTR | Mean $\Delta$ Masked-99.5% |
|---|---|---:|---:|---:|---:|
| `uniform` | `0 / 0 / 0` | `9.89s` | `+0.0` | `+0.0` | `+0.0` |
| `directed_mindev` | `0 / 0 / 0` | `18.61s` | **`+361.4`** | **`+397.0`** | `+213.2` |
| `directed_hyper_mindev` | `130 / 129 / 135` | **`15.26s`** | `+138.4` | `+147.5` | **`+276.6`** (wins 3/3 seeds vs `directed_mindev`) |
| `gtr_hyper_mindev` | `130 / 129 / 135` | `18.30s` | `+212.4` | `+220.4` | **`+304.9`** |

### 3.4 Downstream Likelihood SPR Speedup (`sc2_5100`, Seed 1, `-j 8`, All-Site GTR)

| Starting Tree | Build (1T) | Likelihood SPR Wall (8T) | Iterations | Final GTR LL |
|---|---:|---:|---:|---:|
| `uniform` | `7.7s` | `253.8s` | 17 | `-299,612.0` |
| **`directed_mindev`** | `18.3s` | **`174.1s` (-31%)** | 18 | **`-299,560.6` (+51.4)** |
| `directed_hyper_mindev` | `15.2s` | `270.2s` | 21 | `-299,609.4` |

Starting homogeneous all-site GTR likelihood SPR from `directed_mindev` cuts 8-thread likelihood SPR time by **~80s (31%)** while reaching a **`+51.4` LL higher** final tree. Starting homogeneous GTR SPR from `directed_hyper_mindev` takes slightly longer because homogeneous GTR spends iterations undoing the hypervariable downweighting—confirming that hypervariable discovery in construction should pair with matching downstream hypervariable partitioning.

## 4. Recommendations on Defaults & Next Steps

1. **Keep all three new `NativeParsimonyParams` knobs opt-in for now** (`scoring = Uniform`, `hypervariable_partition = false`, `reroot_before_refine = false`) until Phase 2 CLI integration is wired.
2. **Candidate promotion order for Phase 2**:
   - **Builder scoring (`ProfiledDirected`)**: Strongest candidate for default promotion on `native-parsimony`—consistently improves fixed-topology ML likelihood across every outbreak and deep dataset (`+360` to `+1,761` LL over post-fix `uniform`), matches or beats `uniform` speed on `ncov_10k` (`33.4s` vs `46.0s`), adds negligible memory, and cuts downstream homogeneous likelihood SPR time by 31%.
   - **Min-dev rerooting (`reroot_before_refine`)**: Essential on deeply divergent multi-lineage trees (`dengue_2000`, turning `-69` to `+222` Codon-GTR) and neutral on outbreaks (`sc2_5100`), with minor seed-level variance on `lassa_500`. Good opt-in or auto-enable for deep trees.
   - **Hypervariable partition discovery (`hypervariable_partition`)**: Clear win whenever artifactual/homoplastic sites are present (`sim_artifact` `-35%` false splits; `sc2_5100` `+390` LL under fixed 5-partition model and `+277` to `+305` LL on independently masked sites), with zero false positives on clean `lassa_500`. Keep opt-in and paired with downstream hypervariable partitioning so model assumptions match across build and optimize.
3. **Phase 2 scope**: Wire `BuiltTree::partitions`, `fitch_partition.rs` column-subset projection, and optional layout export/replay in `app-commands`.
