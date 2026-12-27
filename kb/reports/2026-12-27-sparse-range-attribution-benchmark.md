# Attributing the sparse backend's gains across 24 commits

Measures `optimize` with the sparse representation at four revisions spanning
`3cba229e2` to `54d0bb5b5`, to separate the [insertion
origins](../decisions/ancestral-insertion-origins.md) model change from the
three refactor batches that followed it. Adds `sc2/5100` to the three datasets
used by the [insertion model
benchmark](2026-12-24-sparse-insertion-model-benchmark.md) and the [local indel
report](2026-12-26-sparse-local-indel-counts.md), and runs each dataset twice:
once from its reference tree and once building the tree with native parsimony.

The headline: **the speed came from the model change, the memory came from the
refactors, and only `sc2/5100` shows the latter.**

## Arms

| arm | revision | what it adds over the previous arm |
|---|---|---|
| base | `3cba229e2` | — |
| mid1 | `4a3ca2cdd` | insertion origins (`ccfa843b8`), removal of the probabilistic SPR machinery, observation-range refactor |
| mid2 | `999d1cfc0` | local indel counts, and sections 1–2 of the [layout proposal](../proposals/sparse-likelihood-layout-and-arithmetic.md) |
| head | `54d0bb5b5` | sections 3–5 of the same proposal |

Machine: 8 cores, 30.5 GB, otherwise idle. All four are release builds with the
repository's own flags. Three repetitions, the four arms interleaved within each
repetition, one job at a time.

```
treetime optimize --alignment data/<d>/aln.fasta.xz --tree data/<d>/tree.nwk \
  --representation sparse -j 8 --verbosity debug -O <dir>

treetime optimize --alignment data/<d>/aln.fasta.xz \
  --build-tree --tree-builder native-parsimony --seed 1 \
  --representation sparse -j 8 --verbosity debug -O <dir>
```

Outputs are **not** comparable across this range. The model changed at mid1, and
branch lengths move in the fifth significant figure. Optimizer iteration counts
are identical across all four arms everywhere except `lassa/L/500` parsimony,
where base takes 10 iterations and the other three take 9, so the arms otherwise
do the same amount of work.

## Wall time

Minimum of the repetitions, in seconds. Columns A, B and C are the percentage
change contributed by each arm transition.

| dataset | mode | base | mid1 | mid2 | head | A: origins | B: §1–2 | C: §3–5 | total |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| ebola/362 | ref | 0.49 | 0.43 | 0.45 | 0.46 | **−12.2** | +4.7 | +2.2 | −6.1 |
| ebola/362 | parsimony | 0.56 | 0.52 | 0.57 | 0.54 | −7.1 | +9.6 | −5.3 | −3.6 |
| lassa/L/500 | ref | 13.43 | 7.79 | 8.73 | 8.73 | **−42.0** | +12.1 | 0.0 | −35.0 |
| lassa/L/500 | parsimony | 57.32 | 53.45 | 53.33 | 53.49 | −6.8 | −0.2 | +0.3 | −6.7 |
| sc2/5100 | ref | 19.40 | 16.92 | 17.52 | 17.01 | **−12.8** | +3.5 | −2.9 | −12.3 |
| sc2/5100 | parsimony | 37.36 | 36.37 | 37.74 | 36.88 | −2.6 | +3.8 | −2.3 | −1.3 |
| mpox/2000 | ref | 25.16 | 22.06 | 23.07 | 22.66 | **−12.3** | +4.6 | −1.8 | −9.9 |
| mpox/2000 | parsimony | 39.09 | 38.41 | 42.68 | 40.20 | −1.7 | **+11.1** | −5.8 | +2.8 |

Every reference-tree run improves at mid1 by 12 % or more, and lassa by 42 %.
This reproduces the earlier [insertion model
benchmark](2026-12-24-sparse-insertion-model-benchmark.md), which measured
−47 %, −19 % and −14 % for lassa, mpox and ebola on the same commit pair. The
two refactor batches then give nothing back on time: column B is positive on
seven of eight rows and column C is within ±3 % on six of eight. This agrees
with the layout proposal's own end-to-end table, which claimed no speedup.

The parsimony arm is a weaker instrument throughout, because its time is
dominated by the tree build, which none of these commits touch.

## Peak memory

Maximum resident set over the repetitions, in MiB.

| dataset | mode | base | mid1 | mid2 | head | A: origins | B: §1–2 | C: §3–5 | total |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| ebola/362 | ref | 71 | 66 | 68 | 68 | −6.6 | +3.0 | −0.9 | −4.6 |
| ebola/362 | parsimony | 64 | 62 | 63 | 62 | −3.4 | +1.2 | −0.9 | −3.1 |
| lassa/L/500 | ref | 464 | 460 | 477 | 462 | −0.9 | +3.7 | −3.1 | −0.4 |
| lassa/L/500 | parsimony | 440 | 457 | 468 | 465 | +4.0 | +2.2 | −0.6 | +5.7 |
| **sc2/5100** | **ref** | 674 | 595 | 595 | 560 | **−11.7** | −0.0 | **−5.7** | **−16.8** |
| **sc2/5100** | **parsimony** | 758 | 714 | 667 | 627 | **−5.8** | **−6.6** | **−5.9** | **−17.2** |
| mpox/2000 | ref | 814 | 815 | 815 | 814 | +0.1 | −0.0 | −0.1 | 0.0 |
| mpox/2000 | parsimony | 1547 | 1443 | 1466 | 1446 | −6.8 | +1.6 | −1.3 | −6.5 |

`sc2/5100` is the only dataset where the refactors are visible, and there the
gain is spread evenly over all three batches rather than concentrated in the
model change. Its parsimony arm falls by about 6 % at every step. Sections 3–5
alone account for −5.7 % and −5.9 %, which is the first measured effect of that
work: the three datasets the proposal verified against do not show it, because
mpox is flat to within 0.1 % and lassa and ebola are inside their own spread.

`sc2/5100` is also the dataset with the most missing data per genome, which is
where the coverage bookkeeping of the sparse representation does the most work.

## What the parsimony arm does and does not measure

The encoded handover from the tree build to the analysis is live, and it is not
what sets peak memory. With one alignment file and a native method,
[`build_input_tree()`](../../packages/app-commands/src/commands/shared/built_tree.rs)
streams records and keeps only the encoded `Samples`;
[`sampled_source()`](../../packages/app-commands/src/commands/shared/sequence_inputs.rs)
hands those to the analysis with an empty leaf-sequence map, and
[`fitch_partition()`](../../packages/treetime/src/build/fitch_partition.rs)
builds the partition from the sample queries. The alignment is never
materialised a second time.

Sampling RSS every 50 ms and splitting at the log's phase markers shows this
directly, and shows why it does not reach the peak:

| dataset | mode | boundary | peak in build | peak after | overall |
|---|---|---:|---:|---:|---:|
| ebola/362 | parsimony | 0.3 s | 44 M | 62 M | 62 M |
| ebola/362 | ref | 0.2 s | 38 M | 67 M | 67 M |
| lassa/L/500 | parsimony | 45.3 s | 82 M | 458 M | 458 M |
| lassa/L/500 | ref | 0.1 s | 36 M | 467 M | 467 M |
| sc2/5100 | parsimony | 22.5 s | 184 M | 626 M | 626 M |
| sc2/5100 | ref | 6.3 s | 208 M | 556 M | 556 M |
| mpox/2000 | parsimony | 8.4 s | 94 M | 1434 M | 1434 M |
| mpox/2000 | ref | 12.1 s | 416 M | 813 M | 813 M |

The mpox build searches 159,185 candidate placements in 94 MiB, where the
reference arm holds 416 MiB before it has finished parsing. The saving is real
and it is roughly the size of the alignment, but the analysis that follows peaks
five to fifteen times higher, so `%M` never reports it. The 94 MiB figure
answers part of the open measurement in
[N-build-library-and-multi-file-builds-buffer-the-alignment](../issues/N-build-library-and-multi-file-builds-buffer-the-alignment.md),
which cites 76 MB for mpox before the encoding took the consensus of all records
as its reference. The compressed path remains narrow: per
[M-build-native-partitioned-placement](../issues/M-build-native-partitioned-placement.md)
only a sparse whole-alignment partition builds its Fitch partition from the
samples.

A built tree costs more in the analysis than a supplied one because it is less
resolved. The parsimony tree of mpox has 622 internal nodes with a maximum
degree of 292, against 1987 strictly bifurcating nodes in the reference tree,
and wide polytomies are the expensive case for the sparse backward pass, which
holds every child's message live while combining. On sc2 the same asymmetry
appears in the collapse counts: 33 zero-optimal internal edges collapsed on the
built tree against 2608 on the reference tree. Which allocation dominates the
difference has not been isolated.

## Reliability

`mpox/2000` parsimony is bimodal and its row above should be read with care.
Across five repetitions each arm produces three tight values and two that are
about 9 s higher, and the slow runs do not cluster by repetition. Tree search
and optimizer iteration counts are identical across the arms (parsimony 5577
after 3 refinement rounds, 8 iterations), so there is no work difference behind
it. The first pass of this benchmark put head at 45.24 s median where an earlier
five-repetition run on the same binaries had 40.67 s; the configuration was
re-run after freeing 8 GB of a RAM-backed `/tmp`, and the minima are quoted here
for that reason. The one effect that survives both passes is column B: mid2 is
slower than both its neighbours on this configuration in every pass.

Every other row uses minima over three repetitions with spreads under 2 %. These
are single-machine measurements with light background load, and the two batches
whose effects fall inside ±3 % are not resolved by them.
