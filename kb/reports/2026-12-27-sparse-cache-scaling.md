# Sparse count consistency and scaling

## What changed

At `266a44f36` the sparse likelihood already computed canonical counts from the root sequence and edge histories. It still carried a full composition per node after Fitch inference. Rerooting replayed a root-to-node path for each changed unknown mask to keep those counts current.

The [implementation](../proposals/sparse-cache-consistency.md) confines full composition to Fitch construction and model inference. Updating masks during rerooting now takes only interval operations. On a path of depth $d$ where every mask changes, this removes $d$ whole-sequence replays and up to $d(d-1)/2$ edge visits. [Creating a new internal node](../../packages/treetime/src/optimize/topology/new_node_obs.rs) also derives gaps from parent ranges and local indels. It no longer constructs a schedule or copies a sequence for each partition. Rerooting still traverses the tree for coverage, and likelihood messages are still rebuilt.

[Replay checks](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_count_cache.rs) enumerate the canonical counts of whole nodes and every interval aligned to mask boundaries on small trees. They also check gap runs, deletion letters and internal unknown masks. The [builder comparison](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_group_profiles.rs) retains the full compositions for comparison across the conversion. [Split alignment tests](../../packages/treetime/src/optimize/topology/__tests__/test_split_alignment_topology.rs) check the edited histories before likelihood updates. The signed composition check exposed tests applying substitutions to empty counts and an insertion to a sequence with no gaps. The fixtures now supply the corresponding parent states.

## Measurement

Temporary instrumentation in release library tests used a counting wrapper around jemalloc, one Rayon thread and a fresh process per case. The tables give medians of three runs per build. Allocation bytes sum requested sizes including reallocations. Peak RSS includes test startup, alignment construction, and the extra count index prepared for measurement. Timings are indicative. The allocation totals are the more stable comparison.

The baseline used the code at `266a44f36` with the debug-only arithmetic assertion. Both builds used the same driver. Start with 128 leaves, 2,048 sites, branches of 0.01 and the nonuniform test model. Tip $i$ (zero based) has C at $1+(i \bmod 32)$ and A elsewhere, with N at position zero for all but tip zero. The table labels are deep for a ladder peeling off tips in order, balanced for a recursively bisected tree and wide for a star. The suffix gives the number of tips, the alignment length or the value of $k$. For the length series vary only the number of sites on the ladder. For the missing-run series add single Ns at $64+4j+(i \bmod 2)$ for $0 \le j < k$. For the indel series delete $k$ letters from site 64 on every third tip starting with tip zero.

Time initialization through the first marginal update, then prepare path metadata and a fresh index and validate a hit against that index. Increment all lengths by 0.00001 before each of three more updates. Except on stars, move the root to the parent of the final two tips. Measure sparse rerooting after graph inversion and the first subsequent likelihood update separately.

## Rerooting

The ladder shifts coverage of site zero along the entire path. The balanced tree changes only a short path. At 128 tips, each additional site cost the old ladder implementation 252 requested bytes across all allocations, exactly two copies per changed internal node. The new implementation performs zero sequence replays for mask updates.

| Shape and size | Before µs | After µs | Before bytes | After bytes | Allocations before → after |
| --- | ---: | ---: | ---: | ---: | ---: |
| deep-128 | 1,213 | 246 | 629,590 | 92,326 | 1,576 → 1,072 |
| deep-256 | 2,631 | 347 | 1,264,382 | 181,326 | 3,135 → 2,119 |
| deep-512 | 6,101 | 652 | 2,533,870 | 359,230 | 6,251 → 4,211 |
| balanced-128 | 259 | 156 | 112,822 | 87,238 | 1,050 → 1,026 |
| balanced-256 | 308 | 266 | 201,294 | 171,446 | 2,075 → 2,047 |
| balanced-512 | 628 | 564 | 374,374 | 340,262 | 4,125 → 4,093 |
| length-1024 | 914 | 169 | 371,542 | 92,326 | 1,576 → 1,072 |
| length-2048 | 1,147 | 177 | 629,590 | 92,326 | 1,576 → 1,072 |
| length-4096 | 1,711 | 172 | 1,145,686 | 92,326 | 1,576 → 1,072 |
| length-8192 | 2,747 | 243 | 2,177,878 | 92,326 | 1,576 → 1,072 |
| length-16384 | 5,539 | 184 | 4,242,262 | 92,326 | 1,576 → 1,072 |

## Preparation and updates after the change

Times are in µs. The hit column excludes path construction. All hits allocated zero bytes inside `FitchCounts::prepare`. The miss column includes building the persistent tree and copying the exact key. Fit covers three complete length-only updates. Post is the first marginal update after the move. RSS is in MiB.

| Case | Init | Paths | Hit | Miss | Miss KiB | Fit | Fit allocations | Fit MiB | Post | Peak RSS |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| deep-128 | 10904 | 11 | 5 | 110 | 147.6 | 12690 | 25077 | 12.47 | 5335 | 26.5 |
| deep-256 | 20181 | 16 | 9 | 246 | 293.6 | 25246 | 50064 | 25.03 | 10364 | 30.5 |
| deep-512 | 39779 | 35 | 18 | 443 | 585.6 | 49807 | 100011 | 50.16 | 21362 | 36.3 |
| balanced-128 | 10499 | 11 | 5 | 105 | 147.5 | 12616 | 25512 | 11.68 | 4220 | 26.2 |
| balanced-256 | 19724 | 19 | 10 | 224 | 293.5 | 25540 | 50469 | 23.31 | 8436 | 28.9 |
| balanced-512 | 38272 | 74 | 21 | 463 | 585.5 | 48587 | 100272 | 46.54 | 17229 | 34.7 |
| wide-128 | 6399 | 6 | 3 | 65 | 120.0 | 4864 | 10905 | 7.30 | — | 25.4 |
| wide-256 | 11393 | 11 | 6 | 130 | 238.0 | 8728 | 21408 | 14.65 | — | 27.1 |
| wide-512 | 22361 | 21 | 9 | 223 | 474.0 | 16456 | 42339 | 29.30 | — | 30.9 |
| length-1024 | 9151 | 11 | 5 | 111 | 146.6 | 12847 | 25077 | 12.47 | 5240 | 26.0 |
| length-2048 | 10805 | 8 | 5 | 117 | 147.6 | 12682 | 25077 | 12.47 | 5166 | 26.5 |
| length-4096 | 13671 | 7 | 5 | 117 | 149.6 | 12725 | 25077 | 12.47 | 5176 | 27.2 |
| length-8192 | 20020 | 7 | 5 | 128 | 153.6 | 13002 | 25077 | 12.47 | 5130 | 30.1 |
| length-16384 | 32644 | 7 | 5 | 149 | 161.6 | 12791 | 25077 | 12.47 | 4989 | 35.7 |
| runs-4 | 13836 | 12 | 6 | 159 | 267.6 | 20784 | 55854 | 19.10 | 7354 | 27.0 |
| runs-8 | 14930 | 11 | 6 | 199 | 307.6 | 23419 | 67275 | 22.02 | 8308 | 28.0 |
| runs-16 | 16800 | 9 | 6 | 231 | 387.6 | 29260 | 86304 | 27.84 | 10492 | 27.9 |
| indel-128 | 12213 | 9 | 5 | 156 | 180.5 | 16070 | 40884 | 15.96 | 6203 | 26.9 |
| indel-256 | 12556 | 12 | 6 | 184 | 185.9 | 16531 | 40884 | 15.96 | 6138 | 27.0 |
| indel-512 | 12391 | 11 | 6 | 224 | 196.6 | 16652 | 40884 | 15.96 | 6136 | 27.0 |

## Interpretation

- Doubling ladder tips from 128 to 256 to 512 multiplied the bytes allocated during rerooting by 1.96 and 1.98. The corresponding ratios for a balanced tree were 1.97 and 1.98. The ladder still pays for all inverted edges.
- Fit allocation volume roughly doubled with each doubling of tips across all three shapes. With 128 tips and fixed sparse history, three fits requested exactly 13,077,453 bytes at each alignment length. Initial construction still includes dense input and Fitch sequences and grows with alignment length. The result for fits cannot be extrapolated to initialization.
- Increasing the number of missing runs grows the interval index and the work of grouping sites. Increasing the payload length alone left fit allocation volume unchanged. From 128 to 512 letters on 43 deletion edges, a miss requested 16,512 additional bytes, exactly the additional payload copied into the snapshot.
- Keep exact comparisons. Even at 512 ladder tips, preparing paths and checking a hit took about 53 µs against 16.6 ms per fit. A hit still scans the history and the root. The measurements give no reason to introduce version tracking across every in-place edit. They do not bound the cost of arbitrary missing patterns or all future SPR moves.

## Output checks

Ran release `treetime optimize` on the supplied `aln.fasta.xz` and `tree.nwk` with `--representation sparse -j 8` for Ebola/362, Lassa/L/500 and mpox/clade-ii/2000. Model JSON, node data JSON, Newick and NEXUS matched byte for byte in all three comparisons. These runs overlapped other work and serve only as correctness checks.
