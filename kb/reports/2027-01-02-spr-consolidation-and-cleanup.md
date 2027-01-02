# Profiled Parsimony Integration and SPR Cleanup Consolidation

> Report, 2027-01-02. Branch `spr-consolidation` (fast-forwarded to local `sparse-spr`). Baseline control: `profiled-parsimony` at `82ac392be` (12 commits ahead of prior `sparse-spr` at `06c311e97`). Archived experimental reference kept untouched on `adaptive-lh-spr` (`8e674f047`, `85f1a37ec`).

## Revisions and Scope

| Stage | Commit | Summary |
|---|---|---|
| Prior destination (`sparse-spr`) | `06c311e97` | Pre-integration sparse SPR baseline |
| Integrated builder control (`profiled-parsimony`) | `82ac392be` | Fast-forwarded into `sparse-spr`; preserves uniform builder default |
| Cleanup 2a | `08560d190` | Unify attachment preview and insertion via `PreparedAttachment` ([insert.rs](../../packages/treetime/src/build/insert.rs), [spr.rs](../../packages/treetime/src/build/spr.rs)) |
| Cleanup 2b | `555157ac4` | Extract shared pure sparse `restate_child_subs` in [mat.rs](../../packages/treetime/src/build/mat.rs) |
| Cleanup 2c | `8d3c64b6a` | Reuse selected `TargetInfo` metadata and `reaching_indices` in [placement.rs](../../packages/treetime/src/partition/marginal/sparse/placement.rs) |
| Step 3 documentation | `6be711e46` | Restore & correct [adaptive discovery report](2027-01-02-adaptive-likelihood-spr-discovery.md); add reconciled [adaptive discovery](../proposals/adaptive-likelihood-spr-discovery.md) and [builder](../proposals/profiled-mutation-costs-and-hypervariable-partitions.md) proposals |
| Consolidation report (initial) | `6c64ca782` | Initial dated consolidation and cleanup report |
| Validation test hardening | `376d23f59` | Make exact tie-ordering (`zero_arms = false`, traversal vs key order) and endpoint-merge (`zero_arms = true`) assertions mandatory in [test_placement_dense.rs](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_placement_dense.rs) |
| Experimental reference (kept off `sparse-spr`) | `8e674f047`, `85f1a37ec` | Archived on `adaptive-lh-spr` for reproduction; excluded from `sparse-spr` |

All search policies and stopping rules remain strictly unchanged: radius 10, zero count slack relative to the best alternative, shortlist 3, endpoint merging, pendant/slide zero-arm shortcut, local-first prune scheduling with fallback, batch verification, and uniform native builder default.

### Production vs Test Code Size (`82ac392be..376d23f59`)

| File | Production Delta | Test Delta |
|---|---|---|
| [build/insert.rs](../../packages/treetime/src/build/insert.rs) | `+105 / -70` (`+35`) | `+108 / -0` |
| [build/spr.rs](../../packages/treetime/src/build/spr.rs) | `+13 / -6` (`+7`) | `+96 / -0` |
| [build/mat.rs](../../packages/treetime/src/build/mat.rs) | `+28 / -24` (`+4`) | `+136 / -0` |
| [partition/marginal/sparse/placement.rs](../../packages/treetime/src/partition/marginal/sparse/placement.rs) | `+148 / -98` (`+50`) | `+0 / -0` |
| [partition/marginal/sparse/__tests__/test_placement_dense.rs](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_placement_dense.rs) | `+0 / -0` | `+317 / -0` |
| **Total** | **`+294 / -198` (`+96` net)** | **`+657 / -0`** |

## Benchmark Environment and Commands

All measurements ran sequentially on Linux (8 threads, 32 GB RAM) with `RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1`, release builds (`--release`, plus targeted `CARGO_PROFILE_RELEASE_CODEGEN_UNITS=1 CARGO_PROFILE_RELEASE_INCREMENTAL=false` hardware-counter verification for Step 2c), three clean repetitions per timing entry, and independent-process `/usr/bin/time -v` peak RSS (`Max RSS`).

```sh
export RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
# Baseline & final regression checks
cargo clippy -p treetime -p app-commands --lib --tests -- -D warnings
cargo test --release -p treetime --lib -- build:: partition::hypervariable partition::layout_export partition::marginal::sparse:: optimize::__tests__::test_spr_refinement --test-threads=1
cargo test --release -p app-commands --lib -- test_hypervariable_layout test_alignment_partitions --test-threads=1

# Single-round and multi-round LH SPR (ebola_362, ncov_500, mpox_500, rsv_a_1000)
SPR_DIR="$repo/.out/claude-night/<dataset>" SPR_RADIUS=10 SPR_SLACK=0 SPR_SHORTLIST=3 SPR_ROUNDS=<1|10> \
  cargo test --release -p treetime --lib measure_rounds_on_data -- --ignored --nocapture --test-threads=1

# Partitioned optimize --spr on frozen dengue/500 codon+hypervariable layout
treetime optimize --config "$frozen/layout.yaml" -t "$frozen/start.nwk" --spr --keep-root -j 1 -O "$out"

# Builder timing (uniform vs profiled-directed, seed=1, -j 1)
treetime build -a "<fasta>" --tree-builder native-parsimony \
  [--tree-builder-params '{native-parsimony: {scoring: profiled-directed}}'] \
  --seed 1 -j 1 --output-tree-nwk "$out.nwk"
```

## Builder Cleanups (Steps 2a and 2b)

- **2a (`08560d190`):** Unified `preview_attach_state` and `insert` into `PreparedAttachment` (`plan`, `preview_subtree_state`, `apply`). Cheap candidate scans and rejected leaf moves remain free of full edit construction; internal moves plan once and commit the exact same edits on acceptance. Added unit tests covering all six attachment modes with ambiguity and missing data (`preview_matches_committed_state_and_score_across_all_attachment_modes`) and whole-tree recount agreement in both scoring modes (`accepted_spr_deltas_match_whole_tree_recounts_uniform_and_profiled`).
- **2b (`555157ac4`):** Extracted pure sparse `restate_child_subs` shared by `simulated_restate_delta` and `restate`, preserving the `BTreeMap` edge representation. Added unit test `simulated_and_committed_restate_agree_across_reversions_ambiguity_polytomy_and_rebuild_boundary`.

### Builder Performance and Bit-Exact Equivalence (3 clean reps, median `[min–max]`, independent-process peak RSS)

| Dataset / Mode | Control `82ac392be` | Step 2a `08560d190` | Step 2b `555157ac4` | Peak RSS (Ctrl / 2b) | Newick SHA-256 (first 12, all identical) |
|---|---|---|---|---|---|
| `ebola_362` / uniform | `0.140s [0.140–0.160]` | `0.150s [0.150–0.150]` | `0.150s [0.150–0.150]` | `39.8 / 39.9 MB` | `afd6037041fb` |
| `ebola_362` / profiled-directed | `0.170s [0.160–0.170]` | `0.170s [0.170–0.180]` | `0.180s [0.170–0.180]` | `40.3 / 40.2 MB` | `b61ed48cb5a8` |
| `dengue_500` / uniform | `6.010s [5.910–6.020]` | `6.000s [5.990–6.150]` | `5.960s [5.860–6.000]` | `58.1 / 57.9 MB` | `eac638eb715a` |
| `dengue_500` / profiled-directed | `16.530s [16.470–16.580]` | `16.220s [16.100–16.280]` | `16.080s [15.970–16.580]` | `60.9 / 61.2 MB` | `d199f5e57b0b` |
| `lassa_500` / uniform | `33.250s [33.100–33.580]` | `32.890s [32.710–32.900]` | `32.870s [32.540–32.930]` | `76.7 / 78.7 MB` | `cd19c3d0c103` |
| `lassa_500` / profiled-directed | `101.370s [100.750–101.770]` | `100.320s [98.510–100.370]` | `99.430s [99.050–100.030]` | `82.2 / 83.5 MB` | `52991a776808` |

Every builder output across all 6 cases is **100% bit-identical** to `82ac392be`, with `-0.8%` to `-2.7%` median wall-clock speedup on `dengue_500` and `lassa_500`.

## Likelihood Placement Walk Cleanup (Step 2c)

- **2c (`8d3c64b6a`):** In [placement.rs](../../packages/treetime/src/partition/marginal/sparse/placement.rs), replaced `reaching(costs, score)` with `reaching_indices(costs, indices)` to avoid scanning all `PlaceCost` records; introduced `TargetInfo { cost_index, lengths, #[cfg(test)] cost }` built only for selected candidates in `select_within_slack`, removing two full-radius `BTreeMap` allocations per prune and eliminating the linear `places.iter().find(...)` lookup in `fitted_with`; guarded dead non-test `Placement.cost` with `#[cfg(test)]`; replaced `fitted_at: BTreeMap` with `Vec` plus deterministic `.then_with(|| a.target.cmp(&b.target))` tie-breaking while preserving the separate score and row-gathering passes.
- Added dense-oracle unit test `test_target_metadata_matches_dense_across_ties_zero_arms_siblings_missing_and_interleaved_partitions` (hardened in `376d23f59`) with two mandatory unconditional checks:
  - **Part A (`zero_arms = false`):** symmetric mirror targets `T1` and `T2` both survive the cost filter with an exact bit-identical `total_cmp` tie while traversal order visits `T2` before `T1` (opposing ascending `GraphEdgeKey` order `e_t1 < e_t2`), so removing `.then_with(|| a.target.cmp(&b.target))` fails the test.
  - **Part B (`zero_arms = true`):** `T1` and `T2` carry distinct derived substitutions giving `above <= 0.0` at shared upper endpoint `tie`; asserts both survive the pre-merge shortlist, the highest-scoring representative for `tie` survives, all endpoint duplicates are absent, and `audit_zero_arms` records the merges, alongside dense-oracle LH and cached-vs-uncached checks on interleaved codon partitions with identical siblings and missing/deleted ranges.

### 1. Shipped `--profile dist` Validation on Partitioned Dengue (`555157ac4` vs `8d3c64b6a`)

To directly resolve the default `[profile.release]` regression observed on `part_opt dengue_500` (`94.84s -> 99.81s`), clean uninstrumented binaries were built from detached worktrees with `cargo build --locked --profile dist --bin treetime` (fat LTO, `codegen-units = 1`, `incremental = false`, overflow checks off; all `CARGO_PROFILE_*` overrides cleared) and run serially in 5 alternating pairs (`RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1`) on the original frozen `dengue_500` codon + hypervariable inputs:

- **Input provenance (SHA-256):**
  - `layout.yaml`: `ecb965e0c4e0987cd7ccb6f20d0e31f015ef9578afcf831c124ac211d2a8c1f3`
  - `start.nwk`: `bea3f42e2e353b1b8b3ef849ed0718f0dd00a9e422065243a5ec1f3d30193aad`
  - `data/dengue/500/aln.fasta.xz`: `70061eb7cd9656caaac9b81e7b45e66f43898a7d068a95d9b229fbe2e297e986`
  - `data/dengue/500/annotation.gff3`: `581eff99b05823fc3a8802f1b931715af783e05e55f972b34ddfad996f7cc331`
- **Built binary SHA-256:**
  - `treetime_555157ac4`: `be2d95330859852c8f21dc1d2e034401030c8cc1cf19c5f135977e5e0ae31e70`
  - `treetime_8d3c64b6a`: `6579748a19fce0ad3575b3fe19e815f634eb3bca26f6e650c6f26e074504be45`
- **Timed command:**
  ```sh
  /usr/bin/time -v -o "$log.time" timeout 300 "$bin" optimize \
    --config "$frozen/layout.yaml" -t "$frozen/start.nwk" \
    --spr --keep-root -j 1 -O "$out" >"$log.stdout" 2>"$log.stderr"
  ```
- **Output & convergence equivalence (all 10 timed runs + diagnostic `--verbosity info --output-tracelog` pair):**
  - `optimize.nwk` SHA-256: `9a5edbc4cad6bfb7` (identical across all 10 runs and both revisions; matches `82ac392be`).
  - `optimize.model.json` SHA-256: `4c783674f1c5bc51` (identical across both revisions).
  - `trace.tsv`: byte-for-byte identical across all 13 evaluation rows (`sequence` `-161397.047 -> -161152.920` -> SPR cycle 1 accepted `12` moves `-161037.715` -> `-161036.712` -> SPR cycle 2 accepted `0` moves -> `sequence-and-indels` final `-161356.81554490054`, stopped at iteration 4 with `< 0.1` change).

| Revision (`--profile dist`) | Individual Wall Times (s) | Wall Median [Range] | User Median | Peak RSS Median [Range] | `perf stat` Cycles / Instructions / Branches |
|---|---|---|---|---|---|
| `555157ac4` (pre-2c) | `43.78, 42.56, 43.93, 43.69, 44.81` | `43.780s [42.56–44.81]` | `43.610s` | `160.79 MB [160.65–161.52]` | `176.771B / 608.321B / 88.127B` |
| `8d3c64b6a` (Step 2c) | `42.14, 44.26, 44.55, 44.52, 43.90` | `44.260s [42.14–44.55]` | `44.180s` | `165.08 MB [163.43–165.84]` | `177.089B / 608.154B / 88.100B` |
| **Paired delta (`8d3c64b6a - 555157ac4`)** | `[-1.64, +1.70, +0.62, +0.83, -0.91]` | **med `+0.620s`, mean `+0.120s`** | **med `+0.640s`, mean `+0.142s`** | **`+4.29 MB` (`+2.7%`)** | **`+0.18%` cyc / `-167M` (`-0.03%`) inst / `-27M` (`-0.03%`) br** |

**Measured conclusion vs remaining discrepancy:**
- Under the shipped `--profile dist` build, `8d3c64b6a` is **wall-time neutral** on partitioned Dengue (mean paired delta `+0.120s` / `+0.27%`, within `±1.7s` run-to-run variance) while executing `167M` fewer instructions and `27M` fewer branches (`+4.3 MB` peak RSS under jemalloc).
- **Remaining default-`release` discrepancy (reported separately):** Under the development `[profile.release]` (`codegen-units = 16`, `incremental = true`, `lto = "off"`), `part_opt dengue_500` measured `94.84s -> 99.81s` (`+5.2%`) and `rsv_a_1000` measured `8.72s -> 8.93s` (`+2.4%`, untouched `Fit` `+4.5%`). On `rsv_a_1000`, `perf report` established that `ndarray::dimension::offset_from_low_addr_ptr_to_logical_ptr::<Dim<[usize; 1]>>` shifted from inlined (`<0.3%`) to `#1` hotspot (`9.07B` instructions, `7.80%`) across `codegen-units = 16` boundaries; on Dengue, `--profile dist` eliminates the slowdown, while the development `release` discrepancy remains a known `codegen-units = 16` sensitivity rather than an algorithmic regression.
- **Unmeasured allocation/phase breakdown:** Direct allocator call counts and per-phase rejected-prune timings separating `reaching`, target selection, preliminary scoring, and fitting were not separately instrumented and are explicitly left unmeasured.

### 2. Byte-for-Byte Search Equivalence Verification (`82ac392be` vs `8d3c64b6a`)

Temporary test-only tracing was added identically to detached worktrees of `82ac392be` and `8d3c64b6a` (built with identical `--release` settings and kept completely out of timed/production binaries), recording in deterministic order with `f64::to_bits()` hex encoding and stable edge/node IDs:
- **Per prune (`placement.rs`):** `PRUNE` edge ID, `ELIGIBLE` target IDs and summed costs in traversal order, `PRELIM` scores and starting lengths (`above`, `below`, `pendant`) in traversal order, `SHORTLIST_PRE` ordered shortlist before endpoint merging, `SURVIVE` surviving targets after endpoint merging, and `FITTED` targets, costs, fitted lengths, and fitted log-LH in returned order.
- **Per round (`rounds.rs`):** `ROUND` summary (`searched`, `total`, `cands`, `accepted`, final `log_lh`), ordered `CHOSEN` `(pruned, target, lengths, gain)` pairs, `REJECTED` causes/counts/gains, `ATTEMPT` `(moves, predicted, realised)` records, and canonical sorted `TOPO` `(edge: parent->child: length)` state.

All seven traces matched **100% byte-for-byte** (`0` ULP differences, `0` ordering differences, `0` topology/branch-length differences):

| Workload | Exact Match | Trace Size (bytes) | Lines | Prunes | Rounds | SHA-256 (first 16 hex, both revisions) |
|---|---|---|---|---|---|---|
| `dense_partitions_filter` | **Byte-identical** | `124,409` | `1,998` | `153` | `0` | `19b99508169df5a6` |
| `dense_interleaved_indels` | **Byte-identical** | `1,434,054` | `23,532` | `1,374` | `0` | `5d11580871d48a31` |
| `ebola_362` (`SPR_ROUNDS=1`) | **Byte-identical** | `458,542` | `6,618` | `508` | `1` | `13c92c6657f28650` |
| `ncov_500` (`SPR_ROUNDS=1`) | **Byte-identical** | `708,345` | `10,049` | `694` | `1` | `e9509cef34a63b18` |
| `mpox_500` (`SPR_ROUNDS=1`) | **Byte-identical** | `1,995,670` | `24,819` | `695` | `1` | `04b4086ec0bf6630` |
| `rsv_a_1000` (`SPR_ROUNDS=1`) | **Byte-identical** | `831,780` | `14,277` | `1,713` | `1` | `865cb45c6e5cb91b` |
| `ebola_362` (`SPR_ROUNDS=10`, incl. empty round 3) | **Byte-identical** | `1,838,564` | `26,577` | `2,043` | `4` | `5d32994b3c7dcac7` |

### 3. Round-Harness Timings (`release` and `codegen-units = 1` Hardware Counters)

| Benchmark | Rounds | Candidates / Chosen / Accepted | Final Log-LH (Gain) | Control `82ac392be` (default `release`) | Step 2c `8d3c64b6a` (default `release`) | Peak RSS (Ctrl / 2c) |
|---|---|---|---|---|---|---|
| `rounds1 ebola_362` | 1 | `9 / 4 / Some(4)` | `-37030.226 (+2.596)` | `1.040s [1.030–1.040]` | `1.010s [1.000–1.010]` | `66.6 / 66.1 MB` |
| `rounds1 ncov_500` | 1 | `18 / 7 / Some(7)` | `-73691.044 (+46.208)` | `1.470s [1.400–1.490]` | `1.430s [1.430–1.460]` | `71.4 / 71.3 MB` |
| `rounds1 mpox_500` | 1 | `11 / 1 / Some(1)` | `-310447.377 (+3.917)` | `3.420s [3.390–3.480]` | `3.460s [3.390–3.480]` | `259.8 / 260.1 MB` |
| `rounds1 rsv_a_1000` | 1 | `35 / 14 / Some(14)` | `-248820.924 (+19.548)` | `8.720s [8.700–8.780]` | `8.930s [8.730–9.760]` | `125.3 / 125.7 MB` |
| `roundsFull ebola_362` | 4 (incl. empty) | `9,2,3,0` | `-37021.939 (+10.883)` | `3.540s [3.510–3.570]` | `3.430s [3.300–3.490]` | `66.6 / 66.2 MB` |
| `roundsFull ncov_500` | 10 (incl. empty) | `18,15,9,2,2,1,7,3,1,0` | `-73664.441 (+72.811)` | `12.000s [12.000–12.240]` | `11.940s [11.570–12.090]` | `71.3 / 71.1 MB` |
| `part_opt dengue_500` (frozen layout) | full | Newick `9a5edbc4cad6` | `-161356.816` | `94.840s [93.870–94.970]` | `99.810s [98.720–101.500]` | `166.0 / 165.8 MB` |

Rebuilding `555157ac4` (pre-2c) and `8d3c64b6a` (Step 2c) with `CARGO_PROFILE_RELEASE_CODEGEN_UNITS=1 CARGO_PROFILE_RELEASE_INCREMENTAL=false` confirmed consistent instruction, cycle, and `Other`-primitive reductions across all four round-harness fixtures:

| Fixture (`CGU = 1`) | Base Cycles | Step 2c Cycles (Delta) | Base Instructions | Step 2c Instructions (Delta) | `Other` Primitive (Base -> 2c) |
|---|---|---|---|---|---|
| `ebola_362` | `2.748B` | `2.627B` (**`-4.40%`**) | `7.852B` | `7.732B` (**`-1.52%`**) | `50.15ms -> 37.45ms` (**`-25.3%`**) |
| `ncov_500` | `3.528B` | `3.491B` (**`-1.03%`**) | `10.745B` | `10.634B` (**`-1.04%`**) | `69.18ms -> 60.00ms` (**`-13.3%`**) |
| `mpox_500` | `8.449B` | `8.323B` (**`-1.49%`**) | `27.195B` | `27.012B` (**`-0.67%`**) | `114.13ms -> 94.79ms` (**`-16.9%`**) |
| `rsv_a_1000` | `19.940B` | `19.586B` (**`-1.77%`**) | `69.902B` | `69.742B` (**`-0.23%`**) | `308.71ms -> 301.06ms` (**`-2.5%`**) |

## Step 3: Preserved Experimental Evidence

- Restored [2027-01-02-adaptive-likelihood-spr-discovery.md](2027-01-02-adaptive-likelihood-spr-discovery.md) from `85f1a37ec` in documentation-only commit `6be711e46` with a consolidation review note correcting the distance table total to **1,760 sampled prune observations** (71 positive observations, 339.27 gain), retaining the four qualified interpretations, flagging the four harness limitations, and identifying experimental commits `8e674f047` and `85f1a37ec` on `adaptive-lh-spr`.
- Reconciled [adaptive-likelihood-spr-discovery.md](../proposals/adaptive-likelihood-spr-discovery.md) (Steps 1–3, 6 completed on `adaptive-lh-spr`; Steps 4–5 deferred) and [profiled-mutation-costs-and-hypervariable-partitions.md](../proposals/profiled-mutation-costs-and-hypervariable-partitions.md) (Steps 0–6 implemented and integrated at `82ac392be`) with 0 broken relative links.

## Final Verification

Run from clean integration worktree `/home/richard/Projects/treetime-spr-consolidation` at `376d23f59` with `RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1`:

- `cargo clippy -p treetime -p app-commands --lib --tests -- -D warnings`: **0 warnings**
- `cargo test --release -p treetime --lib -- build:: partition::hypervariable partition::layout_export partition::marginal::sparse:: optimize::__tests__::test_spr_refinement --test-threads=1`: **502 passed, 0 failed, 22 ignored** (`154.80s`; up from 498 passed at `82ac392be`)
- `cargo test --release -p app-commands --lib -- test_hypervariable_layout test_alignment_partitions --test-threads=1`: **11 passed, 0 failed** (`1.63s`)
