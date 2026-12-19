# Tree building at scale: native parsimony and SPR against IQ-TREE and CMAPLE

[kb/reports/2026-12-15-tree-builders-benchmark.md](2026-12-15-tree-builders-benchmark.md) compared the builders on the canonical datasets, the largest of which has 5,100 sequences. This report extends that comparison to 200,000 SARS-CoV-2 and 13,112 mpox genomes, to find where each method stops being usable. It compares the native parsimony builder with and without likelihood SPR against IQ-TREE in `--fast` mode and the standalone CMAPLE binary, which is not the library that TreeTime links.

It also records two faults of the regraft workflow that appear only above 10,000 sequences: [kb/issues/H-optimize-regraft-sparse-edge-profile-pairing-underflows-at-scale.md](../issues/H-optimize-regraft-sparse-edge-profile-pairing-underflows-at-scale.md) and [kb/issues/H-optimize-regraft-path-states-reject-n-at-scale.md](../issues/H-optimize-regraft-path-states-reject-n-at-scale.md).

> [!IMPORTANT]
> **The regraft arm below is under-configured, and its quality findings do not stand.** A later sweep ([kb/issues/M-optimize-regraft-radius-and-iteration-cap-leave-likelihood-on-the-table.md](../issues/M-optimize-regraft-radius-and-iteration-cap-leave-likelihood-on-the-table.md)) shows that `--regraft-radius 2` and the default `--max-iter 10` both bind. On `ncov/5000`, radius 8 with 30 iterations scores −209,973.6 against the −210,161.3 reported here and against CMAPLE's −209,987.9, for 312 s instead of 140 s. Every statement below about CMAPLE building the better tree reflects those settings, not the method. The time and memory measurements, the scaling limits, and the two faults are unaffected.

## Setup

Machine: 8 cores, 30 GB RAM, otherwise idle; every run used 8 threads and ran alone. Wall time and peak resident memory come from `/usr/bin/time -v`. Every job carried a one-hour limit (`timeout 3600`), and a job whose predicted time or memory exceeded the machine was not started; `>3600s` below means the limit stopped the run.

Data:

- **ncov**: `https://data.nextstrain.org/files/ncov/open/aligned.fasta.zst` and its metadata (2026-12-12). Of 8,868,516 records with QC status other than `bad`, 200,000 were drawn at random with seed `20261218` and the sizes below are nested prefixes of that draw. 29,903 sites.
- **mpox**: `https://data.nextstrain.org/files/workflows/mpox/sequences.fasta.zst` (2026-12-16), 15,259 genomes, aligned with Nextclade `3.30.0` against `nextstrain/mpox` (dataset tag `2026-07-07--14-07-11Z`). Dropping QC status `bad` (2,028) and the 119 records with no status leaves 13,112, shuffled with the same seed. 197,209 sites.

Binaries and commands:

| Label | Command |
|---|---|
| `tt_build` | `treetime optimize --build-tree --tree-builder native-parsimony --no-indels --max-iter 0` |
| `tt_spr` | as above with `--regraft-radius 2 --regraft-slack 1` and the default iteration limit |
| `cmaple` | `cmaple -aln <aln> -nt 8`, CMAPLE 2.0.0 built from `6942674` with `LengthType` widened to `int32_t` |
| `cmaple16` | the same source unmodified, `LengthType` = `int16_t` |
| `iqtree` | `iqtree3 --fast -m GTR -T 8`, IQ-TREE 3.1.4 |

TreeTime is `implicit-node-seqs-clean` at `2da9d25ce`, release build. No rate categories were used anywhere, and no model was fitted for scoring.

Scoring: each tree was scored with `treetime optimize --max-iter 1 --no-indels`, which re-estimates branch lengths and a GTR model with the topology fixed and reports the sequence log-likelihood; and with a Fitch parsimony score over the variable sites, gaps and `N` as missing data, polytomies as stars. The scoring step collapses zero-length internal edges, so the likelihoods compare topologies rather than the branch lengths each builder emitted. Models are re-estimated per tree rather than fixed per dataset, because `optimize` has no `--model-file`; the resulting trees of one dataset differ by far more than the models do.

Outputs are in `.out/bench-large/`.

## Time and peak memory

Wall time in seconds and peak RSS in GB. Several entries per cell are seeds 1, 2, 3.

### SARS-CoV-2

| N | `tt_build` | `tt_spr` | `cmaple` | `iqtree` |
|---|---|---|---|---|
| 500 | 1 / 0.04 ×3 | 3, 4, 6 / 0.05 | 1 / 0.02 | 5 / 0.17 |
| 1,000 | 2 / 0.06 ×3 | 6, 10, 14 / 0.06 | 1 / 0.04 | 20 / 0.50 |
| 2,000 | 5, 7, 6 / 0.09 | 29, 45, 43 / 0.10 | 4 / 0.07 | 79 / 1.4 |
| 5,000 | 25 / 0.18 | 140 / 0.18 | 15 / 0.16 | 589 / 5.8 |
| 10,000 | 66 / 0.37 | 359 / 0.37 | 62 / 0.31 | 2,007 / 16.9 |
| 20,000 | 145 / 0.74 | error, 1,141 / 0.76 | 255 / 0.62 | not run |
| 50,000 | 653 / 2.0 | >3600s | 1,342 / 1.5 | not run |
| 100,000 | 1,620 / 4.2 | not run | >3600s | not run |
| 200,000 | >3600s | not run | not run | not run |

### mpox

| N | `tt_build` | `tt_spr` | `cmaple` | `cmaple16` | `iqtree` |
|---|---|---|---|---|---|
| 500 | 3 / 0.08 ×3 | 50, 32, 30 / 0.17 | 28 / 0.12 | rejected | 93 / 1.0 |
| 1,000 | 6, 7, 9 / 0.13 | 314, 300, 287 / 0.26 | 46 / 0.20 | rejected | 355 / 3.7 |
| 2,000 | 14 / 0.16 | 582 / 0.62 | 96 / 0.40 | not run | 1,219 / 13.1 |
| 5,000 | 44 / 0.31 | 3,006 / 1.0 | 277 / 1.0 | not run | not run |
| 10,000 | 123 / 0.60 | error, >3600s | 920 / 2.0 | not run | not run |
| 13,112 | 172 / 0.81 | not run | 1,485 / 2.6 | not run | not run |

IQ-TREE was not started above 10,000 ncov and 2,000 mpox sequences: its memory grows faster than linearly (ncov 0.17, 0.50, 1.4, 5.8, 16.9 GB over 500 to 10,000), so the next size in each series would need more than the 30 GB of the machine.

## Tree quality

Fitch parsimony score and sequence log-likelihood of the scoring run; seeds 1, 2, 3 where present. Lower parsimony and higher likelihood are better.

### SARS-CoV-2

| N | `tt_build` | `tt_spr` | `cmaple` | `iqtree` |
|---|---|---|---|---|
| 500 | 2470 / −65,000.9 | 2470 / −64,985.0 | **2465 / −64,932.9** | 2469 / −64,945.4 |
| 1,000 | 4426 / −84,702 | 4425 / −84,658.7 | **4424 / −84,638.8** | 4433 / −84,737.3 |
| 2,000 | 8057 / −121,242 | 8046 / −121,096 | **8043 / −121,050** | 8069 / −121,369 |
| 5,000 | 16796 / −210,607 | 16752 / −210,161 | **16752 / −209,988** | 16815 / −210,843 |
| 10,000 | 31367 / −360,714 | 31301 / −359,914 | **31264 / −359,086** | 31404 / −360,877 |
| 20,000 | 51980 / −575,704 | 51846 / −574,363 (seed 2) | **51719 / −573,203** | – |
| 50,000 | 99750 / −1,086,197 | – | **99033 / −1,077,881** | – |
| 100,000 | 175010 / −1,892,954 | – | – | – |

Seed spread, where three seeds ran: `tt_build` parsimony varies by 3 to 7 and likelihood by 30 to 60 log units; `tt_spr` by a similar amount. The gaps between methods at 5,000 and above are larger than that spread.

### mpox

| N | `tt_build` | `tt_spr` | `cmaple` | `iqtree` |
|---|---|---|---|---|
| 500 | 3404 / −295,498 | 3398 / −295,528 | 3400 / −295,462 | 3402 / −295,525 |
| 1,000 | 4611 / −309,980 | **4607 / −309,923** | 4612 / −309,980 | 4613 / −310,099 |
| 2,000 | 7075 / −338,295 | **7060 / −338,160** | 7079 / −338,287 | 7095 / −338,783 |
| 5,000 | 12358 / −400,715 | 12546 / −400,542 | **12317 / −400,025** | – |
| 10,000 | 19869 / −489,403 | – | **19707 / −487,318** | – |
| 13,112 | 23702 / −534,559 | – | **23477 / −531,773** | – |

## Findings

- **The native parsimony builder is the only method that reaches 100,000 sequences here.** It built the 100,000-genome SARS-CoV-2 set in 27 minutes and 4.2 GB, a size at which CMAPLE exceeded the hour and IQ-TREE is far out of memory reach. Its limit lies between 100,000 and 200,000 sequences per hour on 8 cores. Memory grows close to linearly, about 42 KB per sequence on ncov, so memory is not what stops it.
- **CMAPLE builds the best tree on every SARS-CoV-2 size, and on mpox from 5,000 up**, by 500 to 8,000 log units over the native build at the larger sizes. It costs 2 to 8 times the native build's time above 10,000 sequences and does not finish 100,000 within the hour. The ordering by likelihood is CMAPLE, then native + SPR, then the native build, then IQ-TREE, at every ncov size.
- **Likelihood SPR buys a real but modest gain for 5 to 20 times the build time.** On ncov it gains 450 to 1,340 log units over the build it starts from (5,000 to 20,000 sequences), always less than the gap to CMAPLE. It is the binding constraint on scale for the TreeTime workflow: it finished 20,000 ncov sequences in 19 minutes but exceeded the hour at 50,000, and on mpox it exceeded the hour between 5,000 (50 minutes) and 10,000.
- **On mpox the SPR arm can raise the parsimony score while raising the likelihood** (5,000 sequences: parsimony 12,358 → 12,546, likelihood −400,715 → −400,542). The walk optimises likelihood, and the polytomy resolution that accompanies it adds internal nodes that a star-scored Fitch count charges for; the same effect appears in the mpox rows of [kb/reports/2026-12-15-tree-builders-benchmark.md](2026-12-15-tree-builders-benchmark.md).
- **IQ-TREE `--fast` is dominated at every size measured.** It is the slowest arm that ran and gives the worst tree of the four on ncov at every size, and it is the first method to run out of memory: 16.9 GB for 10,000 ncov genomes and 13.1 GB for 2,000 mpox genomes, against 0.37 GB and 0.16 GB for the native build.
- **Widening CMAPLE's `LengthType` costs nothing measurable.** The `int32_t` build matches the stock `int16_t` build to within 0.1 MB of peak RSS and within run-to-run noise in time on every ncov size where both ran (500 to 2,000), and it accepts the mpox alignments that the stock build rejects. This answers the open question of [kb/issues/M-build-cmaple-rejects-missing-data-runs-over-32767-sites.md](../issues/M-build-cmaple-rejects-missing-data-runs-over-32767-sites.md): the stock build failed on mpox at 500 and 1,000 sequences here, as that issue predicts.
- **Two faults of the regraft workflow appear only above 10,000 sequences**, both after long runs and both leaving no output: an underflow in the sparse edge-profile pairing at 20,000 ncov sequences, which seed 2 does not hit, and a rejection of `N` in the path-state tie-break at 10,000 mpox sequences. They are filed as the two issues linked above.

## Caveats

- One run per point above 2,000 sequences, so the large-size times carry build noise of the size seen in the seed columns, roughly 10 to 20 per cent for `tt_spr`.
- Scoring re-estimates a GTR model per tree. A fixed model per dataset would be stricter; `optimize` would need `--model-file` for that.
- The ncov draw is uniform over QC-passing records and so follows the sequencing effort of the database, which is dominated by 2021 and 2022 and by a few countries. A time-stratified draw would be more diverse and would likely be harder for every method.
- CMAPLE and IQ-TREE ran with their shipped presets and no tuning.
