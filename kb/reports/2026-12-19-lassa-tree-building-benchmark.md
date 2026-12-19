# Tree building on Lassa: the ranking of the low-divergence benchmarks inverts

[kb/reports/2026-12-19-large-scale-tree-building-benchmark.md](2026-12-19-large-scale-tree-building-benchmark.md) compared the native parsimony builder, likelihood regraft, CMAPLE and IQ-TREE on SARS-CoV-2 and mpox, where 1 to 6 per cent of sites vary. This report repeats the comparison on `data/lassa/L`, where **about half of all sites vary**, to see how the methods behave outside the regime the sparse representation and CMAPLE are built for.

Every ordering from the earlier reports reverses.

## Setup

The three `data/lassa/L` alignments, decompressed as they ship. Their nominal sizes are not their sequence counts:

| Dataset | Sequences | Sites | Variable sites |
|---|---|---|---|
| `lassa/L/50` | 40 | 7,889 | 4,066 (51.5%) |
| `lassa/L/200` | 184 | 8,619 | 4,728 (54.9%) |
| `lassa/L/500` | 414 | 10,402 | 5,173 (49.7%) |

For scale, `ncov/500` has 1,923 variable sites in 29,903 (6.4%).

Binaries, machine, timing and scoring as in the December 19 benchmark: 8 threads, one job at a time, one-hour limit, trees scored with `optimize --max-iter 1 --no-indels` and by Fitch parsimony over the variable sites. TreeTime is `implicit-node-seqs-clean` at `ee53684c7`. `reference` is the shipped `data/lassa/L/<n>/tree.nwk`, built with IQ-TREE under GTR+G; our scoring model is GTR without rate categories, so the reference is scored under a different model from the one that produced it and a tree scoring above it here is not necessarily a better tree under its own model.

Arms: `build` is the native parsimony builder alone (`--max-iter 0`); `r<R>i<I>` is the builder followed by likelihood regraft at radius `R` and `--max-iter I` with `--regraft-slack 1`; `r8i30ns` is radius 8 with 30 iterations and **no** slack filter.

## Time and peak memory

| Arm | 40 seqs | 184 seqs | 414 seqs |
|---|---|---|---|
| `build` | 4 s / 0.07 G | 26 s / 0.17 G | 55 s / 0.31 G |
| `r2i10` | 8 s / 0.10 G | crash | crash |
| `r8i30` | 8 s / 0.10 G | crash | crash |
| `r16i30` | 8 s / 0.10 G | crash | crash |
| `r8i30ns` | 12 s / 0.12 G | 87 s / 0.23 G | 182 s / 0.39 G |
| CMAPLE | 25 s / 0.15 G | **674 s / 0.68 G** | **>3600 s** |
| IQ-TREE `--fast` | 0.3 s / 0.02 G | 1.8 s / 0.08 G | **5.7 s / 0.20 G** |

## Tree quality

Sequence log-likelihood and Fitch parsimony score:

| Arm | 40 seqs | 184 seqs | 414 seqs |
|---|---|---|---|
| `build` | −84,218.9 (16,468) | −250,992.2 (50,328) | −408,565.8 (79,794) |
| `r2i10` | −84,128.5 (16,466) | crash | crash |
| `r8i30` | −84,128.5 (16,466) | crash | crash |
| `r16i30` | −84,128.5 (16,466) | crash | crash |
| `r8i30ns` | −83,029.6 (15,884) | −246,604.1 (48,774) | −402,533.2 (77,817) |
| CMAPLE | −83,134.2 (15,931) | −246,602.4 (48,808) | timeout |
| IQ-TREE `--fast` | **−83,018.1 (15,883)** | **−246,460.2 (48,725)** | **−401,160.6 (77,242)** |
| reference | −83,018.1 (15,883) | −246,460.2 (48,725) | −401,258.7 (77,313) |

## Findings

- **IQ-TREE `--fast` dominates, having been dominated everywhere in the earlier benchmarks.** It recovers the reference tree exactly at 40 and 184 sequences, scores above it at 414 under our model, and does so in 0.3 to 5.7 seconds — 32 times faster than our best arm at 414 sequences and more than 600 times faster than CMAPLE at 184. On SARS-CoV-2 it was the slowest arm and gave the worst tree at every size.
- **CMAPLE degrades catastrophically with divergence.** It took 674 seconds on 184 Lassa sequences, having built a 50,000-sequence SARS-CoV-2 tree in 22 minutes, and exceeded the hour on 414. Its log fills with `[calculateSubtreeCost_R_ACGT] Warning: Probability negative...`. This is the regime its approximations exclude: `--max-subs` defaults to 0.067 substitutions per site. Where it finishes, its tree is competitive with ours on likelihood but worse on parsimony (184 sequences: 48,808 against our 48,774).
- **`--regraft-slack 1` is destructive on diverse data, and the radius stops mattering.** At 40 sequences the filtered arms score −84,128.5 against −83,029.6 unfiltered, a loss of **1,099 log units** and 582 substitutions, and radius 2, 8 and 16 give bit-identical results on 665 scored places: the filter binds so hard that the neighbourhood is irrelevant. The filter admits branches whose attachment costs at most one substitution more than the best; with half the sites varying, that is a far tighter relative criterion than the same number is on SARS-CoV-2. See [kb/issues/M-optimize-regraft-slack-is-an-absolute-count-and-overfilters-diverse-data.md](../issues/M-optimize-regraft-slack-is-an-absolute-count-and-overfilters-diverse-data.md).
- **Unfiltered regraft is worth a great deal here**: 6,033 log units over the native build at 414 sequences, against 446 on `ncov/5000`. It still trails IQ-TREE by 12, 144 and 1,373 log units at the three sizes.
- **The native builder alone is not competitive on this data**, 7,405 log units below IQ-TREE at 414 sequences, consistent with [kb/issues/M-build-search-stuck-above-reference-on-divergent-data.md](../issues/M-build-search-stuck-above-reference-on-divergent-data.md).
- **The sparse representation loses its advantage.** Its premise is that each sequence differs from its reference in few places; at 50 per cent variable sites the per-node lists are roughly eight times denser relative to alignment length than on SARS-CoV-2, and our 414-sequence run is 32 times slower than IQ-TREE on an alignment a third the length of SARS-CoV-2's.
- **Lassa is a cheap reproducer for [kb/issues/H-optimize-regraft-sparse-edge-profile-pairing-underflows.md](../issues/H-optimize-regraft-sparse-edge-profile-pairing-underflows.md).** The underflow that needed 20,000 SARS-CoV-2 sequences and 17 minutes fires in about 45 seconds on 184 Lassa sequences, at 3 of 4 seeds with `--regraft-slack 1` and 1 of 3 without it. The fault is therefore not caused by the filter, and "at scale" in the issue's title is a property of low-divergence data, not of the bug.

## Caveats

- One run per point except for the seed checks on 184 sequences.
- The references were built with IQ-TREE under GTR+G and are scored here under GTR without rate categories, which is also the model IQ-TREE `--fast` ran with in this report. That favours the IQ-TREE arms in a comparison of scores, though not by enough to explain the time differences or the CMAPLE timeout.
- These are 40 to 414 sequences. Nothing here says how the methods rank on diverse data at the scale where the SARS-CoV-2 comparison was interesting.
