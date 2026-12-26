# The implicit-node-seqs-clean branch on the canonical tree-building targets

This report compares `implicit-node-seqs` with three successive tips of `implicit-node-seqs-clean` on the four canonical datasets of [kb/reports/2026-12-15-tree-builders-benchmark.md](2026-12-15-tree-builders-benchmark.md), for the workflow this branch rewrites: build a tree with the native parsimony builder, then refine it with likelihood regraft rounds in the optimize loop ([kb/reports/2026-12-15-regraft-rounds-in-the-optimize-loop.md](https://github.com/neherlab/treetime/blob/15a576d39363e0cfb89db73d654dfeaba82d25d0/kb/reports/2026-12-15-regraft-rounds-in-the-optimize-loop.md)). It establishes that the first clean tip reproduces `implicit-node-seqs` exactly, that the second changed both the scoring and the cost, and that the third removes the cost without losing the scoring change.

The branch's own measurements of the same code, on synthetic trees, are in [kb/reports/sparse-regraft-scoring.md](https://github.com/neherlab/treetime/blob/15a576d39363e0cfb89db73d654dfeaba82d25d0/kb/reports/sparse-regraft-scoring.md); the walk is described in [kb/algo/sparse-regraft-walk.md](https://github.com/neherlab/treetime/blob/15a576d39363e0cfb89db73d654dfeaba82d25d0/kb/algo/sparse-regraft-walk.md).

## Setup

Four versions, release builds from the container (`just build-release treetime`):

| Label | Branch | Commit |
|---|---|---|
| `cur` | `implicit-node-seqs` | `84523f4ce` |
| `clean` | `implicit-node-seqs-clean` | `8200bd6e7` |
| `clean2` | `implicit-node-seqs-clean` | `55cbd9aea` |
| `clean3` | `implicit-node-seqs-clean` | `6dcb9eeb7` |

The command below requires a historical build from the table. The current optimizer no longer accepts the regraft flags.

Each version ran all four datasets at seeds 1, 2 and 3, one run per combination, 12 runs per version:

```
treetime optimize --build-tree --tree-builder native-parsimony --no-indels \
  --regraft-radius 2 --regraft-slack 1 --seed <S> -j 8 --verbosity debug
```

Wall time and peak RSS come from `/usr/bin/time -v`. The final likelihood is the last `Iteration N: likelihood ...` line of the debug log, which prints seven significant digits. The trees scored below are each run's `optimize.nwk`, the final optimised tree.

Trees were scored with IQ-TREE 3.1.4. One GTR+F model per dataset was fitted once on that dataset's reference tree `data/<dataset>/tree.nwk`, and every candidate tree of that dataset was then scored under that same fixed model string, so that the numbers compare trees and not models. Two modes: `-blfix`, which keeps treetime's branch lengths, and the default `-te`, which re-optimises the branch lengths with the topology fixed. Runs and scorings were serial on an otherwise idle machine, 8 threads each.

## `clean` reproduces `implicit-node-seqs`

Across all 12 seed/dataset pairs, `cur` and `clean` are the same run:

- the built parsimony tree is byte-identical;
- the final topology and node set are identical, and no node differs in its mutations;
- branch lengths differ by at most 3e-14 (ebola), 1.4e-10 (rsv), 9e-10 (sc2) and 1.4e-15 (mpox);
- treetime's final likelihood agrees to all seven printed digits;
- the IQ-TREE likelihood agrees to 1e-4 in both scoring modes.

The clean-up through `8200bd6e7` is therefore behaviour-preserving, and the rest of this report treats `cur` and `clean` as one baseline.

## Runtime

Mean of the three seeds, in seconds, and mean peak RSS in MB:

| Dataset | `cur` | `clean` | `clean2` | `clean3` | RSS `cur` → `clean3` |
|---|---|---|---|---|---|
| ebola/362 | 2.7 | 2.8 | 2.8 | **1.8** | 51 → 48 |
| rsv/a/1000 | 37.7 | 38.8 | 17.3 | **15.0** | 176 → 145 |
| sc2/5100 | 325.0 | 314.6 | 429.0 | **192.7** | 266 → 202 |
| mpox/clade-ii/2000 | 466.1 | 384.4 | 317.7 | **246.1** | 253 → 225 |

Per-seed times are within 6% of the mean except on sc2 `clean2` (386, 452, 448) and mpox `clean3` (251, 224, 263).

`clean2` made sc2 37% slower than the baseline while making rsv 2.2× and mpox 1.2× faster. That regression is diagnosed below; `clean3` removes it and leaves sc2 1.6× faster than the baseline, the fastest of the four versions on every dataset.

## Likelihood

Final likelihoods are identical whenever the final tree is, and the IQ-TREE differences reproduce treetime's own differences to the digit, in both scoring modes. IQ-TREE log-likelihoods with the branch lengths re-optimised (`-te`), as differences from the `cur`/`clean` baseline, per seed:

| Dataset | `clean2` − baseline | `clean3` − baseline | `clean3` − `clean2` |
|---|---|---|---|
| ebola/362 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| rsv/a/1000 | +12.3 / +0.3 / 0 | −30.0 / +0.3 / 0 | **−42.3** / 0 / 0 |
| sc2/5100 | +22.4 / +37.8 / +23.3 | +20.4 / +41.7 / −11.7 | −2.0 / +3.9 / **−35.0** |
| mpox/clade-ii/2000 | +15.5 / +6.0 / +16.7 | +15.5 / +6.0 / +16.7 | 0 / 0 / 0 |

Absolute values under the fixed model, `-te` mode, seeds 1/2/3:

| Dataset | baseline | `clean2` | `clean3` | Reference tree |
|---|---|---|---|---|
| ebola/362 | −36,132.4 / −36,130.9 / −36,123.3 | same | same | −36,148.1 |
| rsv/a/1000 | −230,586.8 / −230,572.0 / −230,616.0 | −230,574.5 / −230,571.7 / −230,616.0 | −230,616.8 / −230,571.7 / −230,616.0 | −230,558.0 |
| sc2/5100 | −301,419.3 / −301,379.1 / −301,330.3 | −301,396.9 / −301,341.2 / −301,307.0 | −301,398.9 / −301,337.4 / −301,342.0 | −301,179.4 |
| mpox/clade-ii/2000 | −323,170.6 / −323,163.0 / −323,203.8 | −323,155.1 / −323,157.0 / −323,187.1 | −323,155.1 / −323,157.0 / −323,187.1 | −323,588.0 |

`clean2` is better than or equal to the baseline on every seed. The commits in it also fixed the placement scoring itself: on `clean` the predicted and the realised gain of a regraft round diverged widely (a round realising 143.9 predicted 250.5), while on `clean2` and `clean3` they agree to within a fraction of a log unit (176.5 realised against 176.3 predicted).

`clean3` is not bit-equivalent to `clean2`. The final tree is byte-identical on all of ebola and mpox and on rsv seed 2, and differs on rsv seeds 1 and 3 and on all three sc2 seeds. The differences look like search-path noise rather than a change of quality: the signs are mixed (+3.9 as well as −35.0), the two bad seeds are cases where the search stops earlier (rsv seed 1 runs 4 regraft rounds instead of 5, 15,867 places instead of 21,327, and ends 42 log units short), and wherever the search path is unchanged the likelihood is identical. Against the baseline, `clean3` keeps `clean2`'s gain on mpox (+12.7 mean) and sc2 (+16.8 mean) and gives up its small gain on rsv.

> [!IMPORTANT]
> **Investigation required.** One run per seed cannot separate a small systematic loss from search noise. If the rsv seed-1 and sc2 seed-3 deficits matter, the cheap test is more seeds on those two datasets, comparing round counts and places scored rather than only the final likelihood.

## Where `clean2` lost sc2, and how `clean3` got it back

The sc2 regression was localised to one line of `PathStates::overrides`, which `clean2` changed from splitting path pieces on `unknown` to splitting them on `non_char` (unknown ∪ gaps). Rebuilding with both paths behind one-time environment switches and interleaving repeated runs recovered the whole difference: 78.2 / 87.2 / 87.2 s at `non_char` against 61.5 / 65.1 / 65.8 s at `unknown`, on the same input tree and the same two rounds. A flat `perf` profile of that pair agrees: interval-set operations went from 17.7% to 32.0% of samples and allocator traffic from 9.8% to 16.1%, while the numeric kernel's share fell from 10.9% to 7.3%. The kernel did get cheaper, as the branch's synthetic benchmarks report; interval algebra over the gap ranges ate the gain.

Only sc2 regressed because the cost scales with places scored per round times ancestry depth, and sc2 is the only dataset combining many places with a deep tree: 126k places at mean depth 22, against mpox's 247k places at depth 6 and rsv's 5.3k at depth 19.

A second, smaller cost was `InheritedSeq::unresolved_gaps()`, which walked from the frame node to the root intersecting range sets, once per placement — 433,090 calls per sc2 round, 3.3 per place, 12.2 s of thread time — and returned an empty range list on 100% of those calls and on all 919,097 mpox calls.

`clean3` removes both. `128075ee0` replaces the per-placement interval algebra with a `ProfilePath` ([path_states.rs:23-93](https://github.com/neherlab/treetime/blob/128075ee00f5973c1d15b3dbcd47303217990954/packages/treetime/src/partition/marginal/sparse/path_states.rs#L23-L93)) built once per regraft round, in `RegraftWalker::new` ([walk.rs:52-56](https://github.com/neherlab/treetime/blob/128075ee00f5973c1d15b3dbcd47303217990954/packages/treetime/src/partition/marginal/sparse/walk.rs#L52-L56)), which the round calls once through `propose_moves`. It holds a materialised root sequence, a per-edge list of changes and a per-node `Composition`, so a placement reads sites by walking change lists along its ancestry ([path_states.rs:140-183](https://github.com/neherlab/treetime/blob/128075ee00f5973c1d15b3dbcd47303217990954/packages/treetime/src/partition/marginal/sparse/path_states.rs#L140-L183)) instead of intersecting range sets. `unresolved_gaps()` is deleted. On sc2 the cost per place falls from 340 µs to 154 µs, with the same number of rounds and within 1% of the same number of places.

## Reproducing

The runs are scratch data and were not kept. The protocol is the command above, three seeds per dataset, plus per-dataset model fitting and scoring with `iqtree3 -s <aln> -te <tree> -m "GTR{...}+F{...}" [-blfix] -T 8`. Two notes for a repeat:

- score `optimize.nwk`, not `built.nwk`; the latter is the parsimony tree before the optimize loop, and scoring it silently produces a table that looks like a large regression;
- IQ-TREE writes a `*.uniqueseq.phy` copy of the alignment per scoring run (152 MB on sc2, 392 MB on mpox), which exhausts a 16 GB `/tmp`; delete it and the checkpoint after each run.
