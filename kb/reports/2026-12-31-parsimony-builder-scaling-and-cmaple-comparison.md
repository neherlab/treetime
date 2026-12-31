# Native Parsimony Tree Builder Scaling and `cmaple-long` Quality Comparison

Date: 2026-12-31  
Branch: `sparse-spr` (baseline `bffcc0a1e`)  
Hardware: 4 physical cores / 8 threads, 32 GiB RAM; all benchmarks run single-threaded (`-j 1` for `treetime`, `-nt 1` for `cmaple-long`) with at most 3 concurrent processes to avoid SMT contention.

## Summary

Following the polytomy-resolution (`1b378b0c6`) and likelihood-SPR (`fd87aee22`, `bffcc0a1e`) scaling improvements, we profiled and optimized the `native-parsimony` tree builder (`treetime build --tree-builder native-parsimony`) and compared both wall-clock scaling and GTR log-likelihood quality against `cmaple-long` (`/home/richard/Projects/treetime/target/cmaple-long/out/cmaple`, `-m GTR -nt 1`) on low-diversity (`ncov`, `mpox`) and high-diversity (`lassa/L`) datasets.

Headline outcomes (`-j 1`, `--seed 1`):
- **`ncov 10k`** (29.9 kbp): `92.2 s → 27.4 s` (**3.36×** faster), identical parsimony score (`41,239`), peak RSS 306 MiB.
- **`ncov 20k`** (29.9 kbp): `198.2 s → 70.8 s` (**2.80×** faster), parsimony `75,302 → 75,306`, peak RSS 714 MiB.
- **`ncov 50k`** (29.9 kbp): completes in **`325.1 s`** (5.4 min) single-threaded, parsimony `163,668 → 161,430`, peak RSS 1.99 GiB (`~N^1.54` from 10k to 50k).
- **`mpox 10k`** (197.2 kbp, 1.9 GB FASTA): `183.5 s → 40.9 s` (**4.49×** faster), parsimony improved `19,036 → 19,027` (-9), peak RSS 364 MiB.
- **`lassa 500`** (414 tips, 10.4 kbp, 28% divergence): `54.6 s → 20.1 s` (**2.72×** faster), parsimony improved `80,010 → 79,977` (-33), peak RSS 77 MiB.
- **vs `cmaple-long -m GTR -nt 1`**:
  - On **10k low-diversity alignments**, `treetime build + optimize` (without likelihood SPR) is **3.2×–7.3× faster** than `cmaple-long` (`50.0 s` vs `367.0 s` on `ncov 10k`; `112.4 s` vs `358.5 s` on `mpox 10k`), while `cmaple-long` achieves `+1,461` to `+1,574` higher GTR log-likelihood (`~0.15 LL/tip`) because it optimizes GTR directly whereas `native-parsimony` optimizes unweighted parsimony.
  - Adding `treetime optimize --spr` closes the GTR likelihood gap (at 1k tips: within `2.4 LL` of `cmaple-long` on `ncov 1k`, and **`+47.3 LL` ahead** of `cmaple-long` on `mpox 1k`).
  - On **high-diversity `lassa/L`**, `native-parsimony` builds in `3.2–20.1 s` (50–414 tips) and `treetime optimize --spr` improves GTR LL cleanly (`+770 LL` at 50 tips, `+1,787 LL` in cycle 1 at 200 tips), though sparse likelihood SPR is slow on >50%-variable alignments. `cmaple-long` completes on `lassa 50` (`31.0 s`, `+40.3 LL` over `treetime --spr`), but emits `Warning: Probability negative` and stalls in branch-length optimization on `lassa 200` (>180 s) and `lassa 500` (>14 min).

---

## Optimizations Implemented

1. **Single-pass FASTA reading and sparse sample encoding** (`packages/treetime-io/src/fasta.rs`, `packages/treetime-primitives/src/seq.rs`, `packages/treetime/src/build/query.rs`, `packages/treetime/src/build/samples.rs`):
   - Replaced per-line UTF-8 `read_line` + 3-pass validation/uppercasing in `FastaRecords` with `read_until(b'\n')`, sequence capacity preallocation from the first record, and a single-pass `[u8; 256]` accept+uppercase lookup table (retaining exact UTF-8 error reporting on the cold error path).
   - Rewrote `Query::from_seq` from three full-genome scans (`diffs`, `missing`, `gaps`) into one single pass with an `is_canonical` fast path for sites matching the reference.
   - Compacted `StateCounts` from `AsciiTable<Option<usize>>` + `Vec<usize>` to `AsciiTable<u8>` + `Vec<u32>` with an `as_chunks_mut::<4>()` fast path for 4-state DNA.
   - Cut `Reading input` on `ncov 20k` from `18.7 s → 4.1 s` (4.6×) and on `mpox 10k` (1.9 GB) from `50.0 s → ~15 s` (~3.3×).

2. **Alphabet lookup tables & $O(1)$ tree-edge duplicate checks** (`packages/treetime/src/alphabet/alphabet.rs`, `packages/treetime-graph/src/graph_ops.rs`):
   - Replaced SipHash `IndexMap` lookups in `Alphabet` with `AsciiTable<Option<StateSet>>` (`char_to_set`, `canonical_for_char`) and a 16-entry DNA bitmask table for `set_to_char`/`ambiguity_char`, wrapped in `Arc<AlphabetTables>` to keep `Alphabet` compact on the stack.
   - Checked the shorter adjacency list (`target.inbound()` vs `source.outbound()`) in `Graph::add_edge` and `Graph::reparent_edge`, eliminating $O(d^2)$ polytomy insertion scans.

3. **Sparse `fitch_refresh` & shared reference frame** (`packages/treetime/src/build/refresh.rs`, `packages/treetime/src/build/mat.rs`, `packages/treetime/src/build/rebuild.rs`):
   - Built `fitch_refresh` leaf inputs by cloning `frame_columns` and patching only sparse `missing` ranges and `diffs` with two-pointer scans.
   - Stored `Mat::reference` as `Arc<Seq>` and reused a single scratch reference frame across all local rebuild balls in `rebuild_round`.

4. **Exact placement pruning (`SiteSketch` + `prefer` upper-bound seeding) & content-addressed ball memoization** (`packages/treetime/src/build/mat.rs`, `packages/treetime/src/build/placement.rs`, `packages/treetime/src/build/rebuild.rs`, `packages/treetime/src/build/pipeline.rs`):
   - Maintained a 512-bit per-node `SiteSketch` of substituted positions in each subtree for a sound $O(1)$ lower bound `popcnt(mismatch_sketch & node_sketch) + mismatch_slack` in `place_exhaustive`.
   - Dispatched high-divergence queries (`root_cost > 256`, where the 512-bit sketch saturates) to a lightweight depth-only DFS with zero sketch overhead.
   - Skipped pushing leaf children onto the DFS stack, deferred sketch updates past `depth_bound` (and skipped re-scanning `edge_subs` when `diverged == 0`), and kept the `children` sort buffer compact.
   - Pre-evaluated `prefer` (supplied by SPR) along its path to the root before starting DFS and pruned against `best.cost.min(prefer_bound)`, preserving exact `target`, `cost`, and `n_best` while pruning irrelevant clades immediately at the root.
   - Memoized converged local-rebuild subproblems across refinement rounds by a deterministic 128-bit `BallSignature` (`BTreeSet<BallSignature>`) and seeded local-rebuild RNGs from `signature.0` rather than `GraphNodeKey` (which churns during binary SPR detach/re-insert).

---

## Build Scaling Results (`treetime build -j 1 --tree-builder native-parsimony --seed 1`)

### Wall-Clock Summary

| Dataset | Tips | Length | Before (`bffcc0a1e`) | After | Speedup | Parsimony (Before → After) | Peak RSS |
|---|---:|---:|---:|---:|---:|---|---:|
| `ncov 10k` | 10,000 | 29,903 bp | `92.2 s` | **`27.4 s`** | **3.36×** | `41,239 → 41,239` | 306 MiB |
| `ncov 20k` | 20,000 | 29,903 bp | `198.2 s` | **`70.8 s`** | **2.80×** | `75,302 → 75,306` | 714 MiB |
| `ncov 50k` | 50,000 | 29,903 bp | — | **`325.1 s`** | — | `163,668 → 161,430` | 1.99 GiB |
| `mpox 10k` | 10,000 | 197,209 bp | `183.5 s` | **`40.9 s`** | **4.49×** | `19,036 → 19,027` | 364 MiB |
| `lassa 500` | 414 | 10,402 bp | `54.6 s` | **`20.1 s`** | **2.72×** | `80,010 → 79,977` | 77 MiB |

### Phase Breakdown (After, `-j 1`)

| Dataset | Reading input | Placing samples | Fitch refresh (total) | SPR (total) | Local rebuild (total) | Rounds | SPR R1 visits |
|---|---:|---:|---:|---:|---:|---:|---:|
| `ncov 10k` | `2.40 s` | `3.59 s` | `3.17 s` (5×) | `11.43 s` (4 rds) | `6.76 s` (4 rds) | 4 | `1.97M` (was `3.43M`) |
| `ncov 20k` | `4.09 s` | `9.55 s` | `7.12 s` (5×) | `35.74 s` (4 rds) | `14.23 s` (4 rds) | 4 | `6.18M` (was `10.49M`) |
| `ncov 50k` | `10.92 s` | `50.72 s` | `22.64 s` (5×) | `197.49 s` (4 rds) | `43.11 s` (4 rds) | 4 | `25.67M` (~457/subtree) |
| `mpox 10k` | `~15.0 s` | `~3.0 s` | `2.79 s` (5×) | `~10.0 s` (4 rds) | `~8.5 s` (4 rds) | 4 | `0.49M` (was `4.22M`, **8.6× fewer**) |
| `lassa 500` | `0.06 s` | `0.69 s` | `0.13 s` (5×) | `2.57 s` (4 rds) | `16.61 s` (4 rds) | 4 | `24.9k` |

Observed scaling on `ncov` (`10k → 20k → 50k`):
- **Input reading** and **`fitch_refresh`** scale linearly ($O(N)$): `2.4 s → 4.1 s → 10.9 s` and `0.64 s → 1.44 s → 4.5 s` per pass.
- **Total build time** scales as **`~N^1.54`** (`27.4 s → 70.8 s → 325.1 s`). At 50k, SPR accounts for 61% of total time (`197.5 s`) because large near-root SARS-CoV-2 clades saturate the 512-bit sketch, and local rebuild spends `~10 s/round` in `Ball::around` + `build_local_queries` even on Round 4 when only 8 balls are actually rebuilt.

---

## Comparison Against `cmaple-long` (`-m GTR -nt 1`)

All `treetime` and `cmaple-long` trees were evaluated under the same fixed-topology GTR scorer:
```text
treetime optimize -j 1 --alignment <aln> --tree <tree> \
  --no-indels --no-collapse-short-branches --no-merge-shared-mutations --no-hoist-reversions
```

### Low-Diversity Datasets (`ncov` and `mpox`)

| Dataset | `treetime build` | `treetime optimize` (no SPR) | `treetime --spr` (total) | `cmaple-long` (`-m GTR -nt 1`) | GTR LL (`treetime`) | GTR LL (`cmaple-long`, scored in treetime) | $\Delta$ LL (`treetime - cmaple`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `ncov 1k` | — | — | `34.2 s` (`--build-tree --spr`) | `7.9 s` | `-94,804.2` (`--spr`) | `-94,801.9` | `-2.4` |
| `mpox 1k` | — | — | `78.0 s` (`--build-tree --spr`) | `11.4 s` | **`-315,896.0`** (`--spr`) | `-315,943.3` | **`+47.3`** |
| `ncov 10k` | **`27.4 s`** (306 MiB) | `22.6 s` (`50.0 s` total, 495 MiB) | — | `367.0 s` (310 MiB) | `-455,985.9` (build) / `-455,785.5` (opt) | **`-454,212.0`** | `-1,573.5` (no SPR) |
| `mpox 10k` | **`40.9 s`** (364 MiB) | `71.5 s` (`112.4 s` total, 2.5 GiB) | — | `358.5 s` (2.0 GiB) | `-485,286.1` (build) / `-485,229.4` (opt) | **`-483,768.0`** | `-1,461.4` (no SPR) |

### High-Diversity Datasets (`lassa/L`, ~28% pairwise divergence, >50% variable sites)

| Dataset | `treetime build` | `treetime optimize` (no SPR) | `treetime optimize --spr` | `cmaple-long` (`-m GTR -nt 1`) | GTR LL (`treetime`) | GTR LL (`cmaple-long`, scored in treetime) |
|---|---:|---:|---:|---:|---|---|
| `lassa 50` (7,889 sites, 4,066 var) | `3.2 s` (34 MiB, parsimony `16,313`) | `5.3 s` | `128.8 s` (10 moves, converged) | `31.0 s` (130 MiB) | `-83,829.5` (build) → `-83,059.4` (`--spr`, `+770.1`) | **`-83,019.1`** (`+40.3` over `--spr`) |
| `lassa 200` | `12.1 s` (parsimony `49,948`) | `24.0 s` | `>180 s` TO (cycle 1 done) | `>180 s` TO (`4× Warning: Probability negative`) | `-249,498.1` (build) → **`-247,711.5`** (cycle 1, `+1,786.6`) | hung in branch-length opt |
| `lassa 500` (414 tips) | `20.1 s` (77 MiB, parsimony `79,977`) | `~38 s` | `>300 s` (R1–R2: 45 moves, `+2,609 LL`) | `>14 min` TO (`Warning: Probability negative`) | `-408,000` (build) → `-405,390` (R2, `+2,609`) | hung in branch-length opt |

---

## Takeaways

1. **Low-diversity build scaling**: `native-parsimony` now outpaces `cmaple-long` by **8.8×–13.4×** for tree construction (and **3.2×–7.3×** including branch-length + topology optimization without SPR) at 10k tips, because `cmaple-long` scales at `~N^1.50–1.67` from 1k to 10k (`7.9 s → 367 s` on `ncov`; `11.4 s → 358 s` on `mpox`).
2. **Parsimony vs GTR quality gap**: Unweighted parsimony leaves `~0.15 LL/tip` on the table compared to GTR likelihood search (`~1,500 LL` at 10k tips, driven by strong transition/transversion and APOBEC3 rate asymmetries). Likelihood SPR (`--spr`) eliminates this gap (matching or beating `cmaple-long` at 1k tips), so making likelihood SPR fast at 5k–10k (or adding rate-weighted parsimony / lightweight GTR screening) is the key lever for large low-diversity trees.
3. **High-diversity regime (`lassa`)**: `native-parsimony` handles 28%-divergent alignments cleanly and quickly (`20.1 s` for 414 tips), and `treetime`'s exact likelihood SPR remains numerically stable where `cmaple-long`'s linear MAPLE approximation produces negative probabilities and stalls. However, sparse likelihood SPR is slow on Lassa (`18–20 s/round` at 50 tips, `~120–150 s/round` at 414 tips) because >50% of columns are variable and fragment into per-site ranges; high-diversity alignments would benefit from dense likelihood evaluation or 4-state stack prefactor optimization (next item).
