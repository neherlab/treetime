# Release benchmark of local SPR scoring

These measurements describe the experimental implementation at `5f7f4b5`. The local screen runs only in the comparison harness. The CLI uses the grouped walk. For the current comparison, see [kb/issues/M-sparse-local-screen-misses-regraft-candidates.md](../issues/M-sparse-local-screen-misses-regraft-candidates.md).

## Original screen before product sharing

The prototype took 2.12 s against 25.78 s on the 1,989-tip mpox tree and 6.29 s against 14.77 s on the 5,100-tip SARS-CoV-2 tree. The gain persisted when comparing scoring time alone. On the larger mpox fixture, resident memory at the end of the pass fell from 553 to 285 MiB while both processes peaked near 804 MiB.

**Two limits matter for integration.** On the 5,100-tip tree the top three missed the grouped best alternative in 83 of 8,122 searches with alternatives. The largest loss from taking the first choice was 6.15 log units. Rescoring a shortlist cannot recover a discarded candidate. Also, the local method was 3.34 times slower on the synthetic tree with 32 root children. In the [local cache](../../packages/treetime/src/partition/marginal/sparse/walk/local.rs), each outgoing direction originally gathered the other inputs afresh. The [grouped walk](../../packages/treetime/src/partition/marginal/sparse/walk.rs) shares prefix and suffix products across siblings. This is a candidate explanation for the reversal, pending profiling.

[Shared products](#shared-products-at-wide-nodes) address this slowdown. Inspect the placements with large gain errors before replacing the grouped walk. The native mpox build in [the missing-factor measurements](../proposals/sparse-fold-missing-factors.md) had 292 children at the root. The supplied mpox trees here have at most three children per node. Their speedups cannot be extrapolated to those native builds.

## Scope

This compares one pass of the [independent prototype](2026-12-21-sparse-tree-building-review.md#local-disagreement-prototype) with grouped scoring on the same fixed trees. The checkout is based on `21ba4d179` with the pending walk changes and prototype. The [Rust benchmark](../../packages/treetime/src/partition/marginal/sparse/walk/benchmark.rs) is an ignored test. The [driver](../../test_scripts/benchmark_sparse_screen.py) runs each method in a separate process, checks placement identity and reports the [individual trials](2026-12-21-sparse-screen-trials.jsonl).

- Linux, Rust 1.99.1, Cargo release profile, one Rayon thread and one OpenBLAS thread. Three trials per method per case, alternating which method runs first. Times and memory are medians.
- Input branch lengths and one common nonuniform GTR model from `make_nonuniform_gtr`. The real datasets use the supplied Newick trees. The directory labels can differ from the actual numbers of leaves. These trees differ from the native builds in the [large benchmark](2026-12-19-large-scale-tree-building-benchmark.md).
- The grouped walk generates candidates with radius 2 and parsimony slack 1. The likelihood drop limit is disabled. The local method replays the same prunes and ordered alternative edges. Both score home, even when no alternative passes. Both use the original pendant length and the midpoint of each target. No arm fitting, move selection, topology changes or refresh.
- Setup starts after reading the input and constructing Fitch observations. Grouped setup includes a sparse marginal update and walk preparation. Local setup creates the schedule and reference path. Local directional messages are built lazily during scoring, including the first traversal. Use the sum of setup and scoring to compare a fresh pass. Totals are medians of paired sums. The parsimony filter and trace file I/O are timed separately or excluded.
- RSS covers the process including input loading, Fitch construction and the Rust test harness. Peak is GNU time's maximum RSS. End is Linux VmRSS after the last search while the scorer is live. The two counters have different sampling and rounding. A high input peak can obscure differences later in a run.
- Synthetic fixtures have 128 tips and 4,000 columns. The leaf sequences are identical across root degrees for each missingness setting. A higher degree removes internal levels and changes the candidate count as well as the work per placement. The missing cases attempt four 100-site runs per tip, with overlap allowed.

## Timings

Times in milliseconds. G denotes grouped and L local. Speedup is G total divided by L total. Values below one favour grouped scoring.

| Fixture | Tips | Prunes | Alternatives | G setup | G score | G total | L setup | L score | L total | Speedup |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `mpox/clade-ii/500` | 463 | 923 | 4146 | 671.63 | 4282.66 | 5010.52 | 42.57 | 413.00 | 455.14 | 11.01x |
| `mpox/clade-ii/2000` | 1989 | 3975 | 21438 | 3110.84 | 22656.10 | 25776.49 | 163.56 | 1958.83 | 2122.62 | 12.14x |
| `sc2/2844` | 2504 | 4454 | 39022 | 546.53 | 10137.12 | 10672.11 | 27.11 | 4836.28 | 4863.68 | 2.19x |
| `sc2/5100` | 5100 | 10196 | 43264 | 1737.93 | 13070.30 | 14768.33 | 66.12 | 6226.53 | 6292.65 | 2.35x |
| Root 2, complete | 128 | 252 | 1662 | 8.01 | 53.35 | 61.49 | 0.12 | 99.06 | 99.20 | 0.62x |
| Root 2, gaps | 128 | 252 | 1324 | 22.71 | 132.52 | 155.22 | 0.38 | 90.03 | 90.37 | 1.72x |
| Root 2, unknowns | 128 | 252 | 1324 | 20.31 | 114.11 | 134.72 | 0.15 | 90.35 | 90.50 | 1.49x |
| Root 4, unknowns | 128 | 252 | 1372 | 19.69 | 113.32 | 133.59 | 0.15 | 90.07 | 90.22 | 1.48x |
| Root 8, unknowns | 128 | 248 | 1768 | 20.70 | 145.27 | 165.97 | 0.16 | 150.68 | 150.85 | 1.10x |
| Root 16, unknowns | 128 | 240 | 2877 | 19.48 | 329.51 | 348.99 | 0.14 | 825.77 | 825.91 | 0.42x |
| Root 32, unknowns | 128 | 224 | 3387 | 16.73 | 691.59 | 708.32 | 0.14 | 2362.66 | 2362.82 | 0.30x |

## Process memory in MiB

| Fixture | G peak | L peak | G end | L end |
| --- | ---: | ---: | ---: | ---: |
| `mpox/clade-ii/500` | 203.7 | 203.6 | 175.7 | 132.0 |
| `mpox/clade-ii/2000` | 803.8 | 803.9 | 553.1 | 284.7 |
| `sc2/2844` | 179.8 | 179.7 | 141.0 | 137.5 |
| `sc2/5100` | 389.5 | 389.1 | 317.3 | 305.2 |
| Root 2, complete | 26.5 | 24.5 | 26.6 | 24.9 |
| Root 2, gaps | 29.0 | 24.9 | 29.4 | 25.2 |
| Root 2, unknowns | 28.4 | 24.6 | 28.7 | 24.9 |
| Root 4, unknowns | 28.4 | 24.7 | 28.8 | 25.1 |
| Root 8, unknowns | 28.5 | 24.7 | 28.7 | 25.1 |
| Root 16, unknowns | 28.1 | 24.5 | 28.5 | 24.8 |
| Root 32, unknowns | 27.2 | 25.4 | 27.4 | 25.9 |

## Agreement with grouped scores

Each search with an alternative gets one vote. An alternative counts as a hit when its grouped score falls within 0.00001 log units of the grouped best. Top three tests the best grouped score among up to three local alternatives. With home allows either method to keep the original placement. The last column counts searches where the methods disagree on whether the best unoptimised gain exceeds 0.1. This is a diagnostic only. The optimiser refits arms before accepting moves.

| Fixture | Searches | First | Top three | With home | Top three misses | Threshold disagreements |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `mpox/clade-ii/500` | 743 | 99.46% | 100.00% | 99.06% | 0 | 3 |
| `mpox/clade-ii/2000` | 3530 | 98.67% | 99.77% | 98.24% | 8 | 13 |
| `sc2/2844` | 4033 | 95.88% | 98.98% | 95.98% | 41 | 68 |
| `sc2/5100` | 8122 | 94.53% | 98.98% | 90.66% | 83 | 63 |
| Root 2, complete | 252 | 100.00% | 100.00% | 100.00% | 0 | 0 |
| Root 2, gaps | 209 | 100.00% | 100.00% | 100.00% | 0 | 0 |
| Root 2, unknowns | 209 | 100.00% | 100.00% | 100.00% | 0 | 0 |
| Root 4, unknowns | 209 | 100.00% | 100.00% | 100.00% | 0 | 0 |
| Root 8, unknowns | 205 | 100.00% | 100.00% | 100.00% | 0 | 0 |
| Root 16, unknowns | 197 | 100.00% | 100.00% | 100.00% | 0 | 0 |
| Root 32, unknowns | 181 | 98.34% | 100.00% | 98.34% | 0 | 0 |

Gain errors are absolute differences in log likelihood relative to home over individual alternatives. Loss is the grouped score gap between the best alternative and the alternative ranked first by the prototype. Loss excludes home.

| Fixture | Median error | 95th percentile | Max error | Max loss |
| --- | ---: | ---: | ---: | ---: |
| `mpox/clade-ii/500` | 1.24e-08 | 2.61e-05 | 6.69 | 3.24 |
| `mpox/clade-ii/2000` | 6.17e-09 | 9.96e-06 | 4.81 | 2.33 |
| `sc2/2844` | 5.3e-08 | 0.0228 | 8 | 7.73 |
| `sc2/5100` | 0.000422 | 0.00244 | 16.1 | 6.15 |
| Root 2, complete | 5.37e-12 | 2.02e-11 | 2.2e-08 | 0 |
| Root 2, gaps | 6.1e-05 | 0.00493 | 0.812 | 1.82e-12 |
| Root 2, unknowns | 6.1e-05 | 0.00493 | 0.812 | 3.64e-12 |
| Root 4, unknowns | 5.59e-05 | 0.00463 | 0.812 | 3.64e-12 |
| Root 8, unknowns | 3.38e-05 | 0.00408 | 0.812 | 5.46e-12 |
| Root 16, unknowns | 0.000148 | 0.00533 | 0.812 | 1.6e-09 |
| Root 32, unknowns | 0.000685 | 0.00388 | 0.81 | 0.24 |

## Reproduction

The benchmark runs with sharing enabled. The original timings above used the earlier prototype. From the repository root, build the release test binary and pass its path to the driver. The commands need Python 3.10 or newer, jq and GNU time on the search path. Before timing, the driver checks the original ranking targets: loss and median gain error below 0.001 on shared runs, maximum error below 0.00001 on the short seven-tip tree. These are goals for an approximation, not equality tests. Each JSON line includes the individual runs and the quality comparison. Runs are serial. No input files are modified.

```bash
mkdir -p tmp/sparse-screen
./dev/docker/run just test-list-rs --cargo-profile release --lib -p treetime --list-type binaries-only --message-format json > tmp/sparse-screen/binaries.json
binary=$(jq -er '."rust-binaries"[] | select(.kind == "lib" and ."binary-name" == "treetime") | ."binary-path"' tmp/sparse-screen/binaries.json)
python3 test_scripts/benchmark_sparse_screen.py "$binary" \
  synthetic-2-N0 synthetic-2-N100 synthetic-2-G100 synthetic-16-N100 \
  mpox/clade-ii/500 sc2/2844 sc2/5100 mpox/clade-ii/2000 \
  synthetic-4-N100 synthetic-8-N100 synthetic-32-N100
```

## Shared products at wide nodes

At eight or more children the [local screen](../../packages/treetime/src/partition/marginal/sparse/walk/local.rs) caches a [full product](../../packages/treetime/src/partition/marginal/sparse/walk/local/product.rs). For a prune directly at the node, exclude the query and target factors from the original product. For a prune farther away, build a product with the changed input once per search and exclude the target. Subtract logs before normalising and count zeros separately so an excluded zero can restore a state. Ranges with at most two supporting directions retain their identities to detect loss of all data. The current implementation skips a differing row early only when all other states round to zero even after removing two factors. A concentration check alone can erase rare states.

On the same 128-tip, 4,000-column N100 fixtures, the time reversal disappeared. Times include setup and scoring in milliseconds, with three runs per median. The direct column uses the earlier trials. Grouped and shared were rerun together.

| Root children | Direct local | Grouped | Shared local |
|---:|---:|---:|---:|
| 8 | 150.85 | 162.16 | 118.59 |
| 16 | 825.91 | 367.69 | 209.63 |
| 32 | 2,362.82 | 699.80 | 272.30 |

A separate [paired replay](2026-12-21-sparse-wide-check.jsonl) compared the saved pre-sharing binary with the new one on the same grouped trace, checking both placement identifiers and absolute score differences including home. All 8,744 synthetic scores agreed exactly at output precision. On sc2/2844 (2,504 tips), the maximum difference across 43,476 scores was 2.85e-14 or less. Sharing preserves the local approximation. Its top three still missed the grouped best in 41 of 4,033 nonempty searches.

For a star, the driver bypasses candidate filtering and scores every ordered pair plus home. These are synthetic 4,000-column local scoring measurements. They exclude tree construction, branch fitting and topology updates. The 292-child fixture matches the reported root degree only.

| Children | Placements | Seconds | µs per placement | Peak MiB |
|---:|---:|---:|---:|---:|
| 128 | 16,384 | 0.353 | 21.6 | 23.3 |
| 292 | 85,264 | 1.932 | 22.7 | 25.2 |
| 512 | 262,144 | 6.113 | 23.3 | 27.2 |
| 1,024 | 1,048,576 | 25.939 | 24.7 | 32.8 |

Per-placement cost rose 15% over an eightfold increase in degree. Exhaustive search still scores k² placements. The number of explicit sites and missing ranges can also grow with degree. To reduce the pair count, a candidate filter would have to be evaluated for missed improvements.

Reproduce the [wide trials](2026-12-21-sparse-wide-trials.jsonl) using the binary built above. The largest star used one run.

```bash
python3 test_scripts/benchmark_sparse_screen.py "$binary" \
  synthetic-8-N100 synthetic-16-N100 synthetic-32-N100 \
  star-128-N100 star-292-N100 star-512-N100
python3 test_scripts/benchmark_sparse_screen.py "$binary" star-1024-N100 --repeats 1
```
