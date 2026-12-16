# Sparse regraft scoring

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
