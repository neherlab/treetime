# Fitch and sparse marginal timings from September to December

## December 31 update

At `5aae62e8c` the marginal passes took 28–35% less time on Ebola, SC2 and RSV A and 65% less on mpox than in the paired December 30 build. On mpox this brings the marginal time back to roughly the December 28 level, 459 versus 482 ms. October remains faster on all four inputs, with substantially different likelihoods.

The historical columns retain the original measurements for September 9 (`826c3c5c4`), October 15 (`a434245c4`), November 12 (`1e8fbcd8b`) and December 28 (`b0ea84844`). The last two columns are fresh paired runs of the saved December 30 binary (`8736b4ffd` plus local changes) and December 31 HEAD (`5aae62e8c7fb52fc02bd22cc8be03100b024f323`). The December 30 binary is called “current” in the original comparisons below.

I verified the eight input hashes and built the December 31 revision from a Git archive with the [current adapter](../../dev/bench/ancestral/current.rs) included in the test module. Both December builds in this pair use Rust 1.99.1, the same release settings, x86-64-v2, jemalloc and static OpenBLAS. The [runner](../../dev/bench/ancestral/compare.py) used one worker, fixed Newick lengths, JC69, terminal gap filling and each revision’s default folding. Each dataset had one warmup per binary followed by seven alternating pairs of fresh processes. There was no SPR search or branch-length fitting.

### Fitch time in milliseconds

| Input | Sep 9 | Oct 15 | Nov 12 | Dec 28 | Dec 30 | Dec 31 |
|---|---:|---:|---:|---:|---:|---:|
| ebola_362 | 109.3 | 57.5 | 69.6 | 60.7 | 65.0 | 59.0 |
| ncov_500 | 190.5 | 81.7 | 109.9 | 93.3 | 114.5 | 104.4 |
| rsv_a_1000 | 234.4 | 120.2 | 145.4 | 135.2 | 143.8 | 132.4 |
| mpox_500 | 1233.9 | 552.6 | 770.4 | 601.3 | 713.1 | 628.9 |

### Marginal time in milliseconds

| Input | Sep 9 | Oct 15 | Nov 12 | Dec 28 | Dec 30 | Dec 31 |
|---|---:|---:|---:|---:|---:|---:|
| ebola_362 | 24.0 | 20.8 | 160.5 | 117.9 | 104.2 | 74.8 |
| ncov_500 | 42.6 | 35.5 | 217.9 | 172.3 | 123.1 | 80.3 |
| rsv_a_1000 | 270.3 | 222.3 | 315.6 | 541.4 | 482.3 | 330.6 |
| mpox_500 | 128.6 | 100.1 | 3563.4 | 481.6 | 1324.6 | 458.6 |

### Paired comparison of December 30 and 31

| Input | Dec 30 setup, ms | Dec 31 setup, ms | Dec 31 / 30 marginal | Dec 30 total, ms | Dec 31 total, ms | Dec 31 log likelihood | Dec 31 − 30 log likelihood |
|---|---:|---:|---:|---:|---:|---:|---:|
| ebola_362 | 0.27 | 1.55 | 0.72× | 169.9 | 135.3 | -37032.821420092 | +0.000000012 |
| ncov_500 | 0.33 | 1.96 | 0.65× | 237.8 | 186.4 | -73737.251979065 | +0.000289784 |
| rsv_a_1000 | 0.60 | 7.01 | 0.69× | 626.7 | 471.1 | -248840.472324179 | +0.000019938 |
| mpox_500 | 2.71 | 6.20 | 0.35× | 2042.3 | 1093.4 | -310451.294433621 | -0.000063275 |

Setup now includes building the ancestral composition index during Fitch conversion. Total time is the median of the per-process sum of Fitch, setup and both marginal passes. It excludes input parsing. Even with the extra setup, total time fell by 20–25% on the three smaller genomes and 46% on mpox. Likelihoods were identical across repetitions within each build. The largest absolute change between the two builds was 0.000290 on SC2. The comparison includes the index, cursor sweep, layout changes, profile merging and differences in local instrumentation. It cannot isolate the effect of one change.

The 56 measured rows are in `.out/ancestral-compare/5aae62e8c-timings.tsv`. Here `old` denotes the saved December 30 binary and `current` denotes December 31. The build log, executable, revision and summary are alongside the timings.

## Original comparison with September 9

Compared September 9 revision `826c3c5c4` with the current worktree at `8736b4ffd` plus local changes. Both builds use Rust 1.99.1, the current release code generation settings, x86-64-v2 and the same local OpenBLAS archive. Each build retains its revision's pinned Rust dependencies and test allocator. The current library tests use jemalloc and the old tests use the system allocator.

Each tree uses the saved Newick branch lengths, one worker, JC69 and terminal gap filling. Fitch includes leaf attachment. Marginal timing starts after conversion of the Fitch partition and covers the backward and forward passes. Both builds used their own default likelihood settings. Each median comes from seven alternating timed processes after one warmup per binary.

| Input | Old Fitch, ms | Current Fitch, ms | Current / old | Old marginal, ms | Current marginal, ms | Current / old | Current − old log likelihood |
|---|---:|---:|---:|---:|---:|---:|---:|
| ebola_362 | 109.3 | 63.3 | 0.58× | 24.0 | 100.1 | 4.18× | -9.043102 |
| ncov_500 | 190.5 | 114.2 | 0.60× | 42.6 | 122.9 | 2.89× | +130.780048 |
| rsv_a_1000 | 234.4 | 146.9 | 0.63× | 270.3 | 489.8 | 1.81× | +1388.703107 |
| mpox_500 | 1233.9 | 670.2 | 0.54× | 128.6 | 1250.6 | 9.72× | +43.109045 |

The likelihood differences are stable across repetitions and remain unexplained by this benchmark. These timings compare the two implementations as they run on the same inputs. The measured marginal passes do not establish equivalence of their computed likelihoods.

The harness lives under `dev/bench/ancestral`. The benchmark executables, raw timings, build logs and input hashes are in `.out/ancestral-compare`.

## Comparison with origin/rust

The local `origin/rust` ref points to December 28 revision `b0ea84844150f8e59340f18992cd830a440eff43`. I built it in a source copy using the current adapter with the older ASCII constructor. The two builds use the same compiler, release settings, OpenBLAS library and jemalloc test allocator. I reran the previously built current binary alongside it, using seven alternating repetitions and the same inputs. Setup times are in the raw data.

| Dataset | Origin Fitch, ms | Current Fitch, ms | Origin marginal, ms | Current marginal, ms | Current / origin marginal | Origin log likelihood | Current − origin log likelihood | Origin − September log likelihood |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| ebola_362 | 60.7 | 65.4 | 117.9 | 103.5 | 0.88× | -37032.821439 | +0.000019 | -9.043121 |
| ncov_500 | 93.3 | 109.6 | 172.3 | 117.4 | 0.68× | -73737.252194 | -0.000075 | +130.780122 |
| rsv_a_1000 | 135.2 | 152.6 | 541.4 | 509.9 | 0.94× | -248840.471643 | -0.000701 | +1388.703808 |
| mpox_500 | 601.3 | 698.3 | 481.6 | 1309.2 | 2.72× | -310451.292660 | -0.001710 | +43.110755 |

The current marginal pass is faster on Ebola, SC2 and RSV A, and takes 2.72 times as long on mpox. Log likelihoods differ by at most 0.00171 between these two revisions. The much larger differences from September are already present at origin/rust. These runs do not establish the cause of the remaining differences or the mpox timing change.

The per-run results are saved in `.out/ancestral-compare/origin-rust-timings.tsv`. Its `old` label denotes origin/rust.

## November 12 checkpoint

I selected `1e8fbcd8b` as the latest commit on the branch before November 16. I built it in a source copy using the same adapter with the cancellation arguments removed for the older API. It uses the system allocator in library tests, while the current binary uses jemalloc. Both use the same compiler, release settings and OpenBLAS library. The current binary was rerun alongside November on each input, with seven alternating timed pairs after warmup.

| Dataset | November Fitch, ms | Current Fitch, ms | November marginal, ms | Current marginal, ms | Current / November marginal | November log likelihood | Current − November log likelihood | November − September log likelihood |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| ebola_362 | 69.6 | 60.8 | 160.5 | 99.8 | 0.62× | -37033.381647 | +0.560227 | -9.603329 |
| ncov_500 | 109.9 | 106.0 | 217.9 | 114.0 | 0.52× | -73741.046803 | +3.794534 | +126.985513 |
| rsv_a_1000 | 145.4 | 145.2 | 315.6 | 484.4 | 1.53× | -248846.412908 | +5.940564 | +1382.762543 |
| mpox_500 | 770.4 | 660.8 | 3563.4 | 1229.2 | 0.34× | -310458.049220 | +6.754850 | +36.354195 |

Mpox marginal timing across the four snapshots was approximately 0.129 s in September, 3.56 s on November 12, 0.482 s on December 28 and 1.23 s in the latest current rerun. The November log likelihoods were within 6.76 units of the current values on all four inputs. The defaults and implementations differ by revision.

The raw results are in `.out/ancestral-compare/november-timings.tsv`. Its `old` label denotes the November revision.

## October 15 checkpoint

I selected `a434245c4`, the latest commit on the branch before October 16. The October adapter measures the same phases through the historical entry points. October's library test binary uses the system allocator, while the current binary uses jemalloc. Both use Rust 1.99.1, the current release code generation settings and the same OpenBLAS archive. The results are medians of seven alternating runs after warmup.

| Dataset | October Fitch, ms | Current Fitch, ms | October marginal, ms | Current marginal, ms | Current / October marginal | October log likelihood | Current − October log likelihood | October − September log likelihood |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| ebola_362 | 57.5 | 63.8 | 20.8 | 103.9 | 5.00× | -36988.764789 | -44.056631 | +35.013529 |
| ncov_500 | 81.7 | 113.0 | 35.5 | 121.8 | 3.43× | -73761.797732 | +24.545463 | +106.234585 |
| rsv_a_1000 | 120.2 | 147.4 | 222.3 | 491.3 | 2.21× | -249250.693262 | +410.220918 | +978.482189 |
| mpox_500 | 552.6 | 696.8 | 100.1 | 1315.3 | 13.14× | -310388.201804 | -63.092566 | +106.201611 |

The October scores differ from the current scores on all four trees. The absolute differences range from 24.55 to 410.22. November was the first measured snapshot within seven log-likelihood units of the current scores across all four trees. The sparse marginal timing history below is in milliseconds.

| Dataset | September 9 | October 15 | November 12 | December 28 | Current |
|---|---:|---:|---:|---:|---:|
| ebola_362 | 24.0 | 20.8 | 160.5 | 117.9 | 103.9 |
| ncov_500 | 42.6 | 35.5 | 217.9 | 172.3 | 121.8 |
| rsv_a_1000 | 270.3 | 222.3 | 315.6 | 541.4 | 491.3 |
| mpox_500 | 128.6 | 100.1 | 3563.4 | 481.6 | 1315.3 |

Raw October results are in `.out/ancestral-compare/october-timings.tsv`. The `old` label denotes the October build.

## Sparse marginal changes from October 15 to November 12

| Date | Commits | Change |
|---|---|---|
| October 16 | `e3633c3f6`, `70c3fd4c2` | Collect candidate sites in one sorted event list per product. Store sparse profiles and fixed state counts inline. |
| October 20–25 | `99df9ec55`, `4461d4606`, `3ec5c2a3d`, `9199893b1` | Move Fitch and marginal traversal onto scheduled tree scans and store node and edge data in dense key maps. |
| October 28 | `02f2fd490`, `b8603ed6b`, `62d4de5ef`, `20e7fc99c` | Rebuild the Fitch sequences before the backward pass. Track no-data ranges per subtree and omit the factor of a child without data at a site. Exclude those sites from the forward counts and branch-length objective. Retain evidence from descendants below a node whose Fitch state is a gap. |
| October 28 | `107ec665b`, `2a41a522e` | Introduce shared profiles for patterns of missing children, then remove them later the same day. The November checkpoint represents these sites explicitly. |
| November 2–3 | `430a86373`, `b9a87941a`, `303086b14` | Retain outside posteriors for internal nodes without descendant data. Share the equilibrium posterior for columns missing from the entire tree. Fold explicit rows that equal the fixed profile of their state. |
| November 3 | `bd37e861c` | Group identical terms in the branch-length objective. This changes branch-length fitting, which is outside the timed marginal passes. |

The strongest lead for the mpox marginal slowdown from 100 ms to 3,563 ms is the expansion of missing ranges at wide nodes. In the November checkpoint, `backward.rs::combine_child_messages` walks every position in each child's missing ranges and adds candidate events. After deduplication, `candidate_sites.rs::CandidateSiteEvents::finish` reserves one reference slot per distinct candidate position per child. A long missing range in one child can therefore add work across all children of the polytomy. Folding after evaluation can recover shared storage, but the pass has already paid for the candidate events, reference slots and likelihood products.

The November forward pass also walks child-missing ranges one position at a time. In `forward.rs::compute_msg_to_child`, outside posteriors are retained for internal children even with leaf imputation disabled. The separate handling of globally missing columns does not remove this work for ranges with observations elsewhere on the tree.

The fixes changed which evidence contributes to the likelihood. The benchmark shows that likelihood and runtime both changed across the interval. It does not isolate the contribution of any single commit.

### Commit shortlist for the next benchmark

| Priority | Commit | What the comparison brackets |
|---|---|---|
| 1 | `02f2fd490` | The immediate parent of `b8603ed6b`, after the Fitch sequence rebuild and before the backward missing-data correction. |
| 1 | `107ec665b` | The October 28 missing-data corrections with grouping enabled. |
| 1 | `2a41a522e` | The first revision after missing-pattern grouping was removed. |
| 2 | `b8603ed6b` | Measure immediately after the backward correction if the first bracket shows a large jump. |
| 2 | `39a938bcb` | The immediate parent of `2a41a522e`. Compare the pair to isolate grouping removal from intervening changes. |
| 2 | `430a86373`, `303086b14` | Separate the additions for internal nodes without descendant data from the later folding fix if the slowdown remains unexplained after the October brackets. |

Use the same fixed trees and branch lengths and record Fitch, sparse setup, marginal time and log likelihood. Time the backward and forward passes separately when diagnosing the change. On mpox, count missing-site events, distinct candidate sites and reference slots at the widest nodes. The shortlist identifies revisions to measure. Those measurements have not been run.
