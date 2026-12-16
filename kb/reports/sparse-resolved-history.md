# Sparse resolved history

The [follow-up measurements](#phases-46) cover lazy sequence output, tip observations and posterior storage.

## Phases 1–3

The [implementation plan](../proposals/sparse-reconstruction-output.md) separates the parsimony reference, probabilities and reported edits. This comparison uses `fe82c9853` as the baseline. It covers deterministic sparse marginal reconstruction. At this stage Fitch output still stored sequences and used full comparison for mutation reporting.

## Correctness

The two builds produced identical numerical results in all 16 configurations below. For each configuration we compared the tree log likelihood, the transition matrix of expected counts, state residence times, root counts, rate log likelihood at 0.5, 1 and 2, and the branch objective on every edge at lengths 0.0001 and 0.001. The two lengths give 31,712 branch objective comparisons across the matrix.

The 3,344 nontrivial insertion scores from `test_walk_scores_equal_the_regrafted_tree_likelihood` agreed exactly between builds. The test also compares each score with the likelihood after rebuilding the tree. Its 48 cases combine three topologies, whole or codon-split alignments and eight observation patterns. This checks what happens when a moved subtree brings evidence to a previously missing region.

The [compensated reference test](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_group_profiles.rs) changes one root letter and adds compensating substitutions on all outgoing edges. Every resolved sequence and inferred substitution stays identical. Likelihood and transition statistics agree to an absolute tolerance of 1e-10.

The [history tests](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_resolved_history.rs) include a long edge where propagation changes the marginal mode without descendant evidence. The history inherits the resolved parent letter there. Posterior queries and attachment scoring still need the outside distribution. Where the root has a structural gap and a globally unobserved tip has no residue to inherit, marginal imputation uses the equilibrium call.

## Distance and sparse storage

The test-only diagnostic replays Fitch and marginal calls across each tree. Hamming distance counts differences where both letters are canonical and the subtree has residue evidence. The denominator sums comparable positions over nodes. Explicit entries count `profile.variable` across nodes. Corrections count `map_changes` on fixed sites. Substitutions count inferred edge edits before restoring observations.

| Root fanout | Coverage | Differences | Compared | Explicit entries | Fixed corrections | Substitutions |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 2 | Complete | 0 | 12,276,000 | 8,179 | 0 | 2,048 |
| 2 | Partial | 4 | 11,531,883 | 11,284 | 0 | 1,817 |
| 64 | Complete | 0 | 11,532,000 | 8,179 | 0 | 2,048 |
| 64 | Partial | 4 | 10,787,883 | 11,053 | 0 | 1,817 |

The partial-coverage cases have fewer than 0.4 differences per million comparable positions. This measures the intended low-diversity regime. It imposes no cutoff on inference. A separate nonuniform-model fixture forces a supported fixed-site correction and checks replay against a dense oracle. Extending a missing run from 16 to 16,000 sites leaves the number of explicit entries plus fixed corrections and the inferred substitution count unchanged.

## Release comparison

The synthetic JC69 alignment has 512 tips and 12,000 columns. Trees have a binary or 64-way root, balanced binary descendants and edge lengths of 0.0002. The root uses Python `random.Random(837).choices("ACGT", k=12000)`. A second generator seeded with 22 selects four distinct positions per tip and replaces each letter with a uniformly chosen alternative. For partial coverage, a generator seeded with the zero-based tip index draws eight starts with `randrange(11800)`. Six runs of 180 unknowns followed by two of 180 gaps overwrite the sequence in order. Runs can overlap.

Both builds used the same temporary instrumentation in the ancestral pipeline, a fixed Rayon pool and one OpenBLAS thread. Each process reconstructed one tree. Input parsing and pairing precede the inference timer. Inference ends after partition reconstruction. Two successive calls to `stream_sequences` time mutation output alone and then mutation output with all node sequences sent to a counting sink. Full output includes mutations and benefits from warm caches. Timings exclude file serialization. Unknown reporting is enabled. Observed restores the input tip symbols. Imputed keeps resolved calls.

Each cell shows baseline → phases 1–3. Times are median ± median absolute deviation over ten measured processes per build after one warm-up, alternating build order. RSS is the median process peak and includes input and both output calls. It cannot attribute memory to a single stage.

Output volumes matched between builds and between mutation-only and full output. Complete inputs yielded 2,048 records. Partial inputs yielded 5,890 with observations restored and 3,041 with imputation. Records include indels and can include compressed unknown runs. Full output sent 12,276,000 letters for binary trees and 11,532,000 for wide trees. The mutation-only test counts zero calls to materialize descendant sequences.

### Partial coverage

| Root | Threads | Tips | Inference (ms) | Mutation output (ms) | Full output (ms) | RSS (MiB) |
| --- | --- | --- | --- | --- | --- | --- |
| 2 | 1 | Observed | 480.16 ± 8.62 → 470.97 ± 5.96 | 41.13 ± 0.85 → 22.00 ± 0.26 | 44.28 ± 0.58 → 23.21 ± 0.33 | 32.0 → 32.0 |
| 2 | 1 | Imputed | 476.81 ± 8.46 → 471.59 ± 5.88 | 141.85 ± 1.19 → 0.46 ± 0.01 | 253.66 ± 4.08 → 1.61 ± 0.02 | 33.6 → 33.5 |
| 2 | 4 | Observed | 165.69 ± 5.40 → 167.11 ± 7.38 | 12.07 ± 0.21 → 6.83 ± 0.36 | 15.30 ± 0.30 → 7.94 ± 0.32 | 33.4 → 32.5 |
| 2 | 4 | Imputed | 174.99 ± 4.54 → 171.20 ± 4.09 | 43.70 ± 0.26 → 0.30 ± 0.01 | 160.53 ± 4.22 → 1.82 ± 0.05 | 34.2 → 33.9 |
| 64 | 1 | Observed | 546.35 ± 6.69 → 554.25 ± 9.59 | 39.49 ± 0.45 → 17.62 ± 0.19 | 42.53 ± 0.58 → 18.47 ± 0.27 | 31.6 → 32.1 |
| 64 | 1 | Imputed | 567.01 ± 2.63 → 571.51 ± 4.48 | 144.97 ± 0.50 → 0.45 ± 0.01 | 256.19 ± 0.39 → 1.41 ± 0.02 | 33.1 → 33.6 |
| 64 | 4 | Observed | 286.52 ± 4.47 → 300.75 ± 7.27 | 11.30 ± 0.35 → 5.04 ± 0.24 | 14.60 ± 0.25 → 6.14 ± 0.20 | 33.1 → 32.6 |
| 64 | 4 | Imputed | 293.63 ± 5.51 → 318.46 ± 11.78 | 42.74 ± 1.32 → 0.30 ± 0.01 | 157.78 ± 2.10 → 1.44 ± 0.03 | 34.1 → 34.1 |

### Complete coverage

| Root | Threads | Tips | Inference (ms) | Mutation output (ms) | Full output (ms) | RSS (MiB) |
| --- | --- | --- | --- | --- | --- | --- |
| 2 | 1 | Observed | 180.86 ± 0.96 → 181.15 ± 2.38 | 4.07 ± 0.06 → 0.24 ± 0.01 | 5.30 ± 0.08 → 0.75 ± 0.01 | 22.3 → 22.0 |
| 2 | 1 | Imputed | 182.59 ± 1.69 → 178.10 ± 2.13 | 4.21 ± 0.06 → 0.24 ± 0.01 | 5.67 ± 0.09 → 0.72 ± 0.01 | 22.2 → 22.1 |
| 2 | 4 | Observed | 69.96 ± 2.26 → 70.53 ± 0.95 | 1.50 ± 0.13 → 0.23 ± 0.01 | 2.69 ± 0.19 → 0.79 ± 0.03 | 22.0 → 22.0 |
| 2 | 4 | Imputed | 71.41 ± 1.12 → 70.31 ± 1.21 | 1.45 ± 0.06 → 0.24 ± 0.02 | 3.03 ± 0.06 → 0.80 ± 0.04 | 22.0 → 22.3 |
| 64 | 1 | Observed | 235.83 ± 4.67 → 237.57 ± 3.72 | 4.12 ± 0.05 → 0.21 ± 0.01 | 4.96 ± 0.07 → 0.46 ± 0.01 | 21.6 → 21.6 |
| 64 | 1 | Imputed | 231.23 ± 3.19 → 238.21 ± 4.55 | 4.02 ± 0.08 → 0.22 ± 0.00 | 5.01 ± 0.06 → 0.45 ± 0.02 | 21.6 → 21.6 |
| 64 | 4 | Observed | 136.93 ± 1.18 → 139.57 ± 2.52 | 1.36 ± 0.06 → 0.22 ± 0.02 | 2.27 ± 0.08 → 0.48 ± 0.02 | 22.1 → 22.2 |
| 64 | 4 | Imputed | 136.98 ± 0.99 → 141.17 ± 2.38 | 1.42 ± 0.06 → 0.23 ± 0.01 | 2.48 ± 0.12 → 0.46 ± 0.02 | 21.9 → 22.2 |

## Reading the timings

On partial coverage, restoring observations still requires looking up parent letters for requested unknown labels. This is the most expensive output case. Imputed output can consume inferred substitutions directly. Full output times fall by roughly two orders of magnitude for imputation, while inference takes most of the time in either build. These in-memory numbers do not predict FASTA writing speed.

The initial four-thread partial-coverage runs at fanout 64 showed a 5–8% inference slowdown. A second run reversed the starting build and measured 20 processes per build. With observed tips the inference median went from 292.97 ± 7.94 to 290.93 ± 3.76 ms. With imputation it went from 296.78 ± 6.78 to 301.70 ± 3.97 ms. The larger slowdown did not repeat. The median per-process sum of inference and full output went from 309.07 to 297.14 ms with observed tips and from 459.09 to 303.15 ms with imputation. Treat the inference difference as inconclusive.

Median peak RSS changes by less than 1 MiB in every configuration. The measurements give no evidence for a further material memory saving from this change. They also do not justify removing the outside posterior state used by attachment scoring.

## Validation scope

The default-tier library tests passed for `treetime` (3,597) and `app-output` (196). Three tests were already ignored, including the [known root-polytomy entry-count discrepancy](../issues/N-sparse-root-polytomy-keeps-more-contribution-entries.md). The slow and simulation tiers were excluded (21 tests). Clippy passed for both libraries and their tests.

## Phases 4–6

The second comparison measures phases 1–3 → phases 4–6 on the same inputs with the same harness. Both binaries include the resolved history. Each measured stage calls the partition API directly. The timings exclude alignment assembly, construction of the public tip-observation map and file serialization. Process RSS also includes the pipeline finishing its alignment result.

- Fitch and sparse marginal output use a single preorder writer. A last child can reuse the parent's buffer. FASTA-only sinks can skip excluded tips. A mutation-only request retains the required root without creating descendant sequences.
- The initial preorder implementation copied unknown calls one letter at a time. This lost parallelism in the combined output case. The revised implementation clips substitutions and indels to requested ranges during path replay, or borrows the existing parent slice when streaming. It packs maximal changed runs and splits them at gaps or unchanged letters. Split alignments merge the ordered call streams after coordinate mapping.
- Imputation is an output choice. A tip posterior request propagates the parent distribution at missing sites and conditions the outgoing message on observed ambiguity codes elsewhere. The stored effective branch length replaces the retained propagated message. Internal outside groups and explicit posteriors remain available to topology scoring, sampling and posterior queries.
- The split-alignment fixture checks the literal labels `C1R`, `C2N`, `C3N` and `C4T`. The two unknowns form one run despite coming from different partitions. All four flag combinations recover the same two inferred changes. A sink that declines hidden leaves and a mutation-only request both materialize zero descendants on this star tree.

The default-tier run passed 3,600 library tests, 196 output tests and 835 command tests. Eleven command tests used a separate loopback-enabled run. Four pre-existing tests were ignored and 21 slow-tier tests were excluded. Clippy passed on all three crates.

The 16 configurations matched the earlier build and `fe82c9853` exactly for tree and rate likelihoods, transition statistics and the branch objectives above. Event and letter totals matched in every run. On partially observed trees with original symbols restored, mutation extraction was 5.3–7.0× faster and combined output was 2.1–7.9× faster. Median peak RSS for partial coverage fell by 1.3–3.8 MiB. Inference varied from about 7% faster to 3% slower. Wide-tree imputed output took an extra 0.09–0.15 ms. On one thread, borrowing parent slices occasionally makes combined output faster than mutation-only path lookup.

### Partial coverage

| Root | Threads | Tips | Inference (ms) | Mutation output (ms) | Full output (ms) | RSS (MiB) |
| --- | --- | --- | --- | --- | --- | --- |
| 2 | 1 | Observed | 475.30 ± 3.53 → 462.82 ± 2.16 | 22.39 ± 0.21 → 3.22 ± 0.03 | 23.58 ± 0.22 → 2.97 ± 0.04 | 32.0 → 30.3 |
| 2 | 1 | Imputed | 482.21 ± 9.82 → 458.08 ± 3.38 | 0.47 ± 0.01 → 0.45 ± 0.01 | 1.71 ± 0.03 → 1.50 ± 0.01 | 33.6 → 30.3 |
| 2 | 4 | Observed | 178.35 ± 7.21 → 165.78 ± 6.59 | 6.76 ± 0.43 → 1.21 ± 0.09 | 7.93 ± 0.28 → 3.21 ± 0.04 | 32.5 → 31.2 |
| 2 | 4 | Imputed | 171.31 ± 5.02 → 161.66 ± 1.23 | 0.30 ± 0.01 → 0.28 ± 0.01 | 1.80 ± 0.04 → 1.69 ± 0.02 | 33.8 → 30.9 |
| 64 | 1 | Observed | 580.96 ± 11.37 → 543.78 ± 5.75 | 18.46 ± 0.27 → 3.02 ± 0.02 | 19.17 ± 0.34 → 2.89 ± 0.03 | 32.1 → 30.0 |
| 64 | 1 | Imputed | 566.67 ± 7.56 → 559.52 ± 7.76 | 0.45 ± 0.01 → 0.43 ± 0.01 | 1.41 ± 0.03 → 1.50 ± 0.05 | 33.6 → 30.0 |
| 64 | 4 | Observed | 307.60 ± 5.78 → 296.75 ± 7.91 | 5.97 ± 0.70 → 1.12 ± 0.08 | 6.37 ± 0.21 → 3.00 ± 0.06 | 32.5 → 30.9 |
| 64 | 4 | Imputed | 302.45 ± 3.67 → 311.06 ± 10.07 | 0.29 ± 0.01 → 0.28 ± 0.01 | 1.44 ± 0.02 → 1.59 ± 0.04 | 34.1 → 30.3 |

### Complete coverage

| Root | Threads | Tips | Inference (ms) | Mutation output (ms) | Full output (ms) | RSS (MiB) |
| --- | --- | --- | --- | --- | --- | --- |
| 2 | 1 | Observed | 183.33 ± 2.80 → 180.71 ± 2.46 | 0.23 ± 0.01 → 0.24 ± 0.01 | 0.76 ± 0.01 → 0.41 ± 0.01 | 22.1 → 22.1 |
| 2 | 1 | Imputed | 180.89 ± 4.85 → 182.17 ± 1.42 | 0.25 ± 0.01 → 0.22 ± 0.01 | 0.73 ± 0.01 → 0.40 ± 0.01 | 22.0 → 22.1 |
| 2 | 4 | Observed | 69.79 ± 1.32 → 69.56 ± 1.44 | 0.24 ± 0.02 → 0.23 ± 0.01 | 0.85 ± 0.04 → 0.37 ± 0.02 | 22.4 → 21.7 |
| 2 | 4 | Imputed | 71.77 ± 0.54 → 70.40 ± 0.66 | 0.24 ± 0.01 → 0.23 ± 0.01 | 0.84 ± 0.06 → 0.35 ± 0.01 | 22.1 → 21.7 |
| 64 | 1 | Observed | 239.66 ± 5.08 → 235.40 ± 4.80 | 0.22 ± 0.01 → 0.22 ± 0.01 | 0.46 ± 0.01 → 0.30 ± 0.00 | 21.6 → 21.0 |
| 64 | 1 | Imputed | 233.86 ± 4.32 → 232.09 ± 4.94 | 0.22 ± 0.01 → 0.21 ± 0.01 | 0.45 ± 0.01 → 0.29 ± 0.00 | 21.6 → 21.0 |
| 64 | 4 | Observed | 138.21 ± 1.50 → 135.24 ± 1.88 | 0.23 ± 0.02 → 0.23 ± 0.01 | 0.47 ± 0.01 → 0.29 ± 0.01 | 22.1 → 21.3 |
| 64 | 4 | Imputed | 142.56 ± 2.90 → 134.62 ± 0.65 | 0.22 ± 0.01 → 0.21 ± 0.01 | 0.48 ± 0.04 → 0.29 ± 0.00 | 22.2 → 21.2 |
