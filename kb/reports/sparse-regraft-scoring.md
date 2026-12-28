# Sparse regraft scoring

> [!NOTE]
> These measurements are of the [sparse regraft walk](../algo/sparse-regraft-walk.md), which commit `96f52259f` removed. The benchmarks and tests named below are in `b4549ca00`, the last commit that has the walk.

Compared the working tree against `8200bd6e7` using one Rayon thread and one OpenBLAS thread in release mode. The benchmark uses synthetic alignments. It exercises proposal generation with a radius of six, a likelihood drop of ten, parsimony slack of two and a minimum gain of 0.001.

## Proposal benchmark

Run `RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 cargo test --release -p treetime --lib benchmark_regraft -- --ignored --nocapture`. The ignored benchmark prints the number of placements and total microseconds for 50 proposals over all prunable edges, then the selected move count and predicted gains from a separate round. Each fixture has seven tips and 24 columns.

Median milliseconds per proposal round over ten alternating runs following one warm-up. The number of alternatives excludes optimisation of the stay, which runs in both modes.

| Fixture | Alternatives | Before | After |
|---|---:|---:|---:|
| Binary, complete | 0 | 1.751 | 1.543 |
| Binary, complete | 3 | 3.219 | 2.576 |
| Wide, unknown runs | 0 | 2.330 | 2.064 |
| Wide, unknown runs | 3 | 3.864 | 3.120 |
| Polytomies, gaps | 0 | 2.587 | 2.196 |
| Polytomies, gaps | 3 | 4.599 | 3.521 |

Median process peak RSS was 22.1 MiB before and 22.2 MiB after. Each fixture selected one move with three alternatives. The binary predicted gain was identical. On the two other fixtures the gains changed by less than 0.001 after removing the artificial minimum branch length at the original polytomy. The changed baseline can affect decisions near the acceptance threshold.

## Round profile

Separate scratch builds timed each phase on a balanced binary tree of 128 tips and 4,000 columns. Each tip had two shared changes, four random substitutions and four potentially overlapping runs of 100 unknowns. The benchmark used three alternatives. The first iteration warmed up the process. Each subsequent iteration started from a fresh copy of the same reconstruction. The table gives medians of five iterations in milliseconds. Proposal time includes the first three rows and walk setup.

| Phase | Before | After |
|---|---:|---:|
| Parsimony screening | 5.3 | 5.3 |
| Traversal and initial scoring | 542.1 | 548.7 |
| Candidate optimisation | 242.7 | 175.2 |
| **Proposal total** | **791.6** | **730.6** |
| Conflict selection | 1.1 | 1.1 |
| Topology repair | 1.3 | 1.3 |
| Marginal update | 22.8 | 23.2 |

Both builds scored 5,862 places, chose 16 moves and reached a sequence log-likelihood of −10600.036794874657. Peak process RSS was 34.29 and 34.16 MiB respectively. This is a single process per build. The small RSS difference gives little evidence for a memory change. Retaining the tables may cost more for larger shortlists, more partitions or more variable sites. Traversal and initial scoring account for roughly three quarters of proposal time after the change.

## Stage 5 — Traversal and conflict selection

Compared with `d817d304e` using the same release settings. The larger workload also ran with a 16-way root over 16 balanced groups of eight tips. Times below are median milliseconds for five rounds after warm-up. Each build ran in one process per tree. The traversal column is included in proposal time.

| Root degree | Places | Traversal before → after | Proposals before → after | Conflict selection before → after |
|---|---:|---:|---:|---:|
| 2 | 5,862 | 524.1 → 510.0 | 697.8 → 690.9 | 0.996 → 0.074 |
| 16 | 6,810 | 856.5 → 830.4 | 1,037.3 → 1,018.7 | 0.538 → 0.068 |

Both trees selected 16 moves in each build. Before and after, the final sequence log-likelihood was −10600.036794874657 for the binary tree and −10591.637867048052 for the 16-way root. A scratch diagnostic compared the selected edges in order against the original pairwise conflict check under 20 gain assignments per tree. All matched. This extra check ran during warm-up only and cloned proposals. Process peak RSS includes that work and rose from 34.1 to 35.3 MiB and from 33.5 to 34.8 MiB respectively. These runs cannot establish a memory saving.

With three alternatives on the small fixtures, median proposal time went from 2.391 to 2.402 ms for the binary tree, 2.917 to 2.785 ms for the wide tree and 3.332 to 3.335 ms for the gapped polytomy. The main measurable improvement is in conflict selection. It accounts for a small fraction of the full round.

## Initial likelihood scoring within the stage 5 walk

A scratch release build timed table construction, initial propagation and likelihood evaluation, and message combination separately. The 128-tip workload above used four runs per tip with fixed start coordinates and either unknowns or gaps. The table reports median milliseconds over five rounds following a warm-up, with one worker. Traversal includes the next three timing columns plus crossing edges, propagating carried messages, maintaining the shortlist and other walk overhead. It excludes parsimony screening and subsequent branch optimisation. Timers add overhead, so compare columns within this run.

| Root degree | Runs | Places | Traversal | Build tables | Propagate and score | Combine messages in combine_keyed | Rows per table |
|---|---|---:|---:|---:|---:|---:|---:|
| 2 | Complete | 6,616 | 254 | 106 | 27 | 89 | 43.8 |
| 2 | 10 unknowns | 6,470 | 384 | 180 | 32 | 137 | 62.2 |
| 2 | 10 gaps | 6,470 | 406 | 196 | 33 | 138 | 69.5 |
| 2 | 100 unknowns | 5,862 | 540 | 276 | 39 | 189 | 108.8 |
| 2 | 100 gaps | 5,846 | 768 | 417 | 59 | 241 | 190.7 |
| 16 | 100 unknowns | 6,810 | 851 | 352 | 49 | 408 | 127.4 |

For 100 unknowns on the binary tree, 166 ms of table construction went to forming groups, counting their states and adding their rows. State counting alone took 62 ms over about 98,000 groups. For 100 gaps, explicit site selection and filling explicit rows took 258 ms, compared with 97 ms for unknowns. Both table construction and message combination use `keyed_sites`, which expands frame gaps. The walk also materialises indel ranges as individual reference differences in `crossed`.

The two long-run cases selected 16 moves each and ended within 6e-9 log-likelihood units, but scored different numbers of placements. This is a comparison of separate searches. The timing experiment did not isolate the source of the difference. Compare the same targets with parsimony screening and likelihood pruning disabled before changing gap handling.

## Shared layout and inherited gap references

The baseline is the stage 5 working tree. The revised walk uses the nearest ancestral reference over noncanonical runs, retains insertions and unresolved gaps, and shares the layout of explicit sites and grouped counts between message combination and scoring. It no longer constructs and sorts a second set of site events. The numerical likelihood kernel is unchanged.

The small release benchmark above, with three alternatives and ten alternating measurements per build, took 2.385 → 2.265 ms on the binary fixture, 2.805 → 2.663 ms on the wide fixture and 3.320 → 3.120 ms on the gapped polytomy. Predicted gains matched. Median process peak RSS went from 21.9 to 20.5 MiB.

The larger synthetic workload used one process per case and build, alternating build order between cases. Times are medians of five measured rounds after warm-up, in milliseconds. Proposal time includes table construction. The layout refactor changed the internal timing probes, so these are approximate comparisons. Peak RSS includes the test harness and scratch diagnostics.

| Root degree | Runs | Table construction | Proposal total | Mean rows per table | Peak RSS (MiB) |
|---|---|---:|---:|---:|---:|
| 2 | Complete | 107.9 → 82.6 | 345.6 → 294.1 | 43.8 → 43.8 | 26.4 → 30.1 |
| 2 | 10 unknowns | 179.4 → 153.8 | 509.0 → 455.2 | 62.2 → 62.2 | 28.8 → 32.4 |
| 2 | 10 gaps | 199.2 → 155.1 | 543.6 → 456.9 | 69.5 → 62.3 | 29.3 → 32.5 |
| 2 | 100 unknowns | 278.0 → 249.7 | 748.7 → 678.7 | 108.8 → 108.8 | 32.5 → 34.6 |
| 2 | 100 gaps | 423.4 → 286.7 | 1044.2 → 777.4 | 190.6 → 130.9 | 34.5 → 38.3 |
| 16 | 100 unknowns | 356.7 → 322.2 | 1076.7 → 997.3 | 127.4 → 127.4 | 32.3 → 35.3 |

Each workload ended with the same move count and final sequence log-likelihood as its own baseline. On the 100-gap workload the number of scored placements changed from 5,846 to 5,886. The profile comparison does not establish identical search paths or lower process memory.

### Separating screening and score differences

The revised walk compared the 100-gap and 100-unknown inputs at radius six, matching placements by pruned edge, target edge and radius. With both filters disabled all 14,344 placements matched. The maximum absolute score difference was 3.46 × 10⁻⁵. A scratch build setting `FOLD_RELATIVE_TOL` to zero reduced it to 2.62 × 10⁻¹⁰. Production keeps the existing tolerance.

Parsimony slack two alone retained 8,938 placements for unknowns and 9,037 for gaps. Adding the likelihood drop threshold of ten retained 5,862 and 5,886 respectively. Both runs of the diagnostic gave the same counts at both tolerance settings. The first divergence is in screening, which uses Fitch substitutions. The test does not establish which search is preferable.

### Sharing inherited changes with the parsimony filter

The synthetic unknown input has 519 Fitch substitutions. The gap input has 518. At zero-based position 1971, three of the four tips in a clade have no data. With unknowns, Fitch assigns A to the clade and records T to A on edge 88. With gaps, A reappears through an insertion on edge 79. Comparing inherited parent and child letters recovers the change on edge 79. Both representations then have 519 changes and differ only in the placement of this one.

Compared with `55cbd9aea`, the revised walk preserved every placement and score for each input separately, with both filters disabled, with slack two alone, and with slack two and a drop of ten. Between encodings, the symmetric differences in placement sets were 0, 99 and 24 respectively. The largest absolute score difference on shared placements remained 3.46 × 10⁻⁵. Thus the reference correction alone did not change the search on this workload. The two encodings can assign different letters to internal nodes with little evidence.

The following single-threaded release measurements used the same scratch instrumentation in both builds. The fixtures have 128 tips, 4,000 columns, and either complete data or four runs per tip of the indicated length. Each cell gives the median of five rounds after one warm-up, in milliseconds, before and after the change. The round includes proposals, selection, topology repair and the marginal update. Each round starts from the same reconstruction. Peak RSS covers the whole process in MiB.

| Root degree | Runs | Screening | Proposals | Full round | Peak RSS |
|---|---|---:|---:|---:|---:|
| 2 | Complete | 4.99 → 4.18 | 303.15 → 289.71 | 311.77 → 297.93 | 29.45 → 30.18 |
| 2 | 10 unknowns | 5.17 → 4.45 | 462.51 → 452.83 | 477.25 → 467.32 | 32.59 → 32.81 |
| 2 | 10 gaps | 5.23 → 4.63 | 472.43 → 457.44 | 487.75 → 472.4 | 32.93 → 32.9 |
| 2 | 100 unknowns | 5.36 → 4.57 | 692.38 → 689.57 | 717.05 → 714.63 | 35.83 → 36.28 |
| 2 | 100 gaps | 5.47 → 5.47 | 795.5 → 823.47 | 823.01 → 852.09 | 37.91 → 37.77 |
| 16 | 100 unknowns | 14.04 → 11.54 | 990.36 → 968.41 | 1013.58 → 991.63 | 35.64 → 35.57 |

All six pairs agreed on scored placement count, number of selected moves and final log-likelihood. Five round times fell by 0.3–4.4%. The 100-gap round took 3.5% longer. Screening accounted for less than 2% of each round, and peak RSS changed by less than 1 MiB. With one process per build and fixture these timings provide limited evidence of a speed difference.

The seven-tip binary `REAPPEARING` fixture gives a case where the correction matters. In the first four columns, A, B and C have gaps, D and E carry A, and F and G carry T. At radius six with slack two and no likelihood pruning, the previous filter kept four extra placements. The revised filter agrees with the costs calculated from dense inherited sequences.

### Substitution profiles with gap and unknown ranges treated alike

Compared the working tree with `06a033366`. The profile reference is prepared once per round. Positions with informative descendants below a gap use a descendant letter. A wholly missing child contributes no change. Both arms of a binary root use the same two child endpoints for parsimony screening. The likelihood calculation still evaluates the arms separately.

The small release tests compare every unfiltered placement at the tolerance of the sparse likelihood calculation. A second check compares the screened placement identities and the non-overlapping moves chosen after branch optimisation. Both cover four gap patterns, three tree shapes and two partition layouts. The patterns include a gapped root, a residue reappearing below a gap and a clade with shared deletions. Rebuilt tree likelihood checks also cover the first two patterns.

The larger synthetic comparison uses the same round settings and timing boundaries as above, without the individual phase timers. Each build and case runs in a fresh process with one Rayon and one OpenBLAS thread. The harness copies the original reconstruction before each timed round. Each time is the median of five rounds after warm-up. Peak RSS includes the test process. The three alternatives and the stay are optimised.

The deep tree joins 32 balanced four-tip clades successively along a single backbone. It has 128 tips and 4,000 columns. Tips in group `i` share three 40-column runs with their group and a 42-column run starting at `800 + 87j` for each even `j` from `i` through 30. These nested runs exercise repeated lookups below long stretches of shared missing data. The paired inputs replace each gap with an unknown while keeping the tree and all observed residues fixed. This is a synthetic stress test. It does not measure the original sc2 workload.

The placement comparison uses the pruned edge, target edge and radius as the identity. Both encodings produced the same set in every row. The following counts are per encoding. The last column compares unoptimised insertion log-likelihoods.

| Tree | All placements | Slack 2 | Slack 2 and drop 10 | Largest absolute difference |
|---|---:|---:|---:|---:|
| Deep, nested runs | 13,448 | 7,276 | 5,485 | 1.84 × 10⁻⁵ |
| Balanced, 100-column runs | 14,344 | 8,938 | 5,862 | 3.46 × 10⁻⁵ |

The earlier balanced-tree discrepancies of 99 and 24 placements disappear. These tests establish agreement on the measured inputs. Profile folding still permits small differences in log-likelihood. Near a pruning or gain threshold they can change a decision.

The following table gives milliseconds before and after the change, including round setup in the proposal time. The full round also includes move selection, topology repair and a marginal update. RSS is in MiB.

| Tree and coverage | Proposals | Full round | Peak RSS |
|---|---:|---:|---:|
| Deep, shared gaps | 2249.5 → 742.8 | 2280.5 → 768.2 | 34.7 → 34.0 |
| Deep, shared unknowns | 1948.2 → 660.4 | 1965.1 → 677.2 | 30.8 → 31.4 |
| Balanced, 100 gaps | 771.2 → 666.9 | 798.0 → 694.0 | 37.2 → 35.9 |
| Balanced, 100 unknowns | 676.9 → 569.7 | 700.9 → 594.0 | 34.4 → 34.4 |
| Balanced, complete | 291.9 → 252.4 | 300.2 → 260.7 | 28.4 → 28.5 |
| Root degree 16, 100 unknowns | 951.3 → 861.9 | 974.9 → 885.8 | 34.2 → 33.5 |

The selected pairs of pruned and target edges and the final sequence log-likelihood matched the baseline in each workload. Full rounds on the deep tree were about three times as fast. Peak process memory changed by at most 1.3 MiB. The two encodings of the deep tree selected the same ten moves. Both encodings of the balanced tree with missing runs selected the same sixteen moves.
