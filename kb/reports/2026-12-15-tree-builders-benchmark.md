# Tree builders with and without optimize, current branch against `rust`

This report compares the tree builders of `treetime optimize --build-tree`: native parsimony with and without likelihood SPR (`--regraft-radius 2 --regraft-slack 1`), IQ-TREE, CMAPLE and FastTree. Each runs alone (`--max-iter 0`, the inferred tree scored) and followed by the default `optimize` loop, which includes the indel term. Binaries: this branch at `9ce813e57` (`cur`) and the `rust` branch at `1ae952278` (`rust`), which has no likelihood SPR.

## Setup

One run per binary, dataset and arm, release builds, 12 threads, wall time and peak resident memory from `/usr/bin/time` (the external builders are linked libraries, so their memory is included). The builders ran with their shipped presets: IQ-TREE `fast` (GTR, 2 initial trees, 2 iterations), FastTree JC+CAT, CMAPLE default. Every tree is scored by IQ-TREE 3 with the topology fixed under one GTR+F model per dataset (the fits of [kb/reports/2026-12-15-regraft-rounds-in-the-optimize-loop.md](https://github.com/neherlab/treetime/blob/15a576d39363e0cfb89db73d654dfeaba82d25d0/kb/reports/2026-12-15-regraft-rounds-in-the-optimize-loop.md)), and by its Fitch parsimony score with gaps and `N` as missing data (polytomies scored as stars; the scorer matches the score that the native builder logs). The native build is not deterministic, so every native arm is its own build: the spread between `np_build` and `np_opt` rows of the same binary is part build noise. FastTree ran only on `cur` and not on mpox, after its sc2 run took 19 minutes. CMAPLE rejects mpox/clade-ii/2000: its sequence length (197 kb) exceeds the `LengthType` of the linked build. Outputs are in `.out/bench-builders/`.

## Time (s) and peak memory (MB)

| Arm | ebola/362 | rsv/a/1000 | sc2/5100 | mpox/clade-ii/2000 |
|---|---|---|---|---|
| native, build, cur / rust | 0.4 / 1.9 | 7 / 16 | 35 / 87 | 9 / 63 |
| native + optimize, cur / rust | 0.5 / 2.8 | 10 / 15 | 30 / 129 | 12 / 95 |
| native + optimize + SPR, cur | 2.5 | 17 | 120 | 75 |
| IQ-TREE, build, cur / rust | 2.6 / 3.3 | 17 / 18 | 320 / 331 | 307 / 305 |
| IQ-TREE + optimize, cur / rust | 2.3 / 5.4 | 17 / 26 | 349 / 372 | 310 / 430 |
| CMAPLE, build, cur / rust | 1.0 / 2.1 | 78 / 77 | 85 / 94 | rejected |
| CMAPLE + optimize, cur / rust | 1.0 / 2.4 | 77 / 82 | 92 / 111 | rejected |
| FastTree, build / + optimize, cur | 24 / 25 | 85 / 85 | 1,116 / 1,140 | not run |

| Arm | ebola/362 | rsv/a/1000 | sc2/5100 | mpox/clade-ii/2000 |
|---|---|---|---|---|
| native + optimize, cur / rust | 48 / 119 | 191 / 554 | 270 / 1,789 | 185 / 3,045 |
| native + optimize + SPR, cur | 57 | 199 | 290 | 338 |
| IQ-TREE + optimize, cur / rust | 160 / 426 | 766 / 824 | 9,315 / 9,312 | 11,695 / 11,695 |
| CMAPLE + optimize, cur / rust | 109 / 341 | 583 / 1,041 | 852 / 4,977 | rejected |
| FastTree + optimize, cur | 202 | 452 | 3,516 | not run |

## IQ-TREE log-likelihood under the fixed model, and parsimony

| Arm | ebola/362 | rsv/a/1000 | sc2/5100 | mpox/clade-ii/2000 |
|---|---|---|---|---|
| native, build, cur | −36,138.1 (1005) | −230,616.8 (28025) | −302,067.4 (26418) | −323,292.9 (5577) |
| native + optimize, cur | −36,141.2 (1005) | −230,603.3 (28025) | −301,895.5 (26400) | −323,507.8 (5579) |
| native + optimize, rust | −36,145.7 (1006) | −230,993.9 (28060) | −301,928.6 (26398) | −323,474.0 (5578) |
| native + optimize + SPR, cur | −36,127.6 (1005) | −230,584.4 (28028) | −301,521.0 (26371) | −323,608.5 (5587) |
| IQ-TREE, build, cur | −36,148.9 (1007) | −230,607.4 (28030) | −302,361.3 (26434) | −323,517.7 (5579) |
| IQ-TREE + optimize, cur | −36,143.8 (1006) | −230,571.1 (28023) | −301,854.2 (26390) | −323,689.7 (5590) |
| IQ-TREE + optimize, rust | −36,142.2 (1006) | −230,559.0 (28023) | −301,844.7 (26392) | −323,849.4 (5598) |
| CMAPLE, build | −36,141.7 (1007) | −231,725.2 (28325) | −301,118.3 (26332) | rejected |
| CMAPLE + optimize, cur | −36,137.4 (1007) | −231,721.2 (28324) | −301,056.7 (26332) | rejected |
| FastTree, build, cur | −36,139.4 (1006) | −230,910.6 (28086) | −302,498.1 (26482) | not run |
| FastTree + optimize, cur | −36,142.2 (1006) | −230,898.6 (28084) | −302,255.4 (26445) | not run |
| Reference `tree.nwk` | −36,148.1 | −230,558.0 | −301,179.4 | −323,588.0 |

The `rust` CMAPLE rows equal the `cur` ones within 0.2. The `rust` native rsv build is a poor one (parsimony 28060).

## SPR and the indel term from one built tree

To separate likelihood SPR from build noise and from the indel term, the tree built in the `np_spr` run of each dataset was optimised four ways with `cur` (IQ-TREE log-likelihood, parsimony):

| Dataset | Default | Default + SPR | `--no-indels` | `--no-indels` + SPR |
|---|---|---|---|---|
| ebola/362 | −36,135.0 (1005) | −36,127.6 (1005) | −36,130.7 (1005) | −36,123.3 (1005) |
| rsv/a/1000 | −230,607.5 (28027) | −230,584.4 (28028) | −230,605.4 (28026) | −230,582.4 (28027) |
| sc2/5100 | −301,951.6 (26401) | −301,521.0 (26371) | −301,945.8 (26401) | −301,494.8 (26371) |
| mpox/clade-ii/2000 | −323,545.7 (5583) | −323,608.5 (5587) | −323,320.8 (5583) | −323,167.8 (5572) |

SPR gains 7, 23 and 430 to 450 log units on ebola, rsv and sc2 under either setting, and 153 on mpox with `--no-indels`. On mpox the indel term costs 225 log units without SPR and 440 with it, and turns the SPR gain into a loss: from the built tree with 622 internal nodes, the default runs end with 972 (no SPR) and 1,024 (SPR), the `--no-indels` runs with 621 and 624. On the other datasets the indel term costs 2 to 26 log units. Under the default, treetime's own sequence log-likelihood of the same tree is lower than under `--no-indels` (mpox −325,167.7 against −323,305.1 at the start of the loop), and the final phase with the indel term drops it by about 1,900 after the regraft phase. See [kb/issues/M-optimize-indel-term-counts-gap-runs-as-deletions.md](../issues/M-optimize-indel-term-counts-gap-runs-as-deletions.md).

## Findings

- The current branch builds and optimises in 1.5 to 8 times less time and 2.5 to 16 times less memory than `rust` with the native builder (sc2: 30 s and 270 MB against 129 s and 1.8 GB; mpox: 12 s and 185 MB against 95 s and 3.0 GB). With external builders the builder dominates, and the treetime part of the memory falls (CMAPLE + optimize on sc2: 0.85 GB against 5.0 GB).
- Native parsimony with likelihood SPR gives the best tree on ebola and the second best on rsv (after IQ-TREE + optimize) and sc2 (after CMAPLE) among the arms of the current branch, at a fraction of IQ-TREE's time and memory (sc2: 120 s and 290 MB against 349 s and 9.3 GB for IQ-TREE + optimize, and 333 log units better).
- CMAPLE gives the best sc2 tree, 464 log units above native + SPR and above the reference tree, in 92 s; it is poor on the more diverse rsv (1,100 log units below the others) and cannot take mpox.
- IQ-TREE's `fast` preset gains little over native parsimony; FastTree's default is the slowest, the worst on sc2, and on rsv better only than CMAPLE.
- `optimize` improves the IQ-TREE score of every built tree on rsv and sc2, and of the IQ-TREE and CMAPLE trees on ebola. On ebola the native and FastTree `+ optimize` rows score 3.1 and 2.8 below their build rows. On mpox `optimize` lowers the score in both binaries, because of the indel term.

## Corrections

Mon 21 Dec 2026: the findings gave 451 log units for native + optimize + SPR over IQ-TREE + optimize on sc2, while the table gives 333.2 (-301,521.0 against -301,854.2). The time and memory ratios against `rust`, the rank of FastTree on rsv and the effect of `optimize` on ebola now follow the tables as well. The measured values are unchanged.
