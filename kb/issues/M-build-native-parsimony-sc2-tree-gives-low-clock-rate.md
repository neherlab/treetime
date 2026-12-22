# The native-parsimony tree of sc2/5100 gives a clock rate below the range of ML trees

`timetree` with the default least-squares rerooting dates the `native-parsimony` tree of `data/sc2/5100` with a lower clock rate and an earlier root than the reference tree. Two of three seeds miss the acceptance range: the spread of the reference tree and the IQ-TREE `fast` tree in the builder benchmark, widened by 10% on the rate and by 0.4 years on the root date ([7.4e-4, 9.6e-4], [2019.0, 2019.9]).

| Tree                       | Fitch score | Clock rate | Root date | Clock-filter outliers | In range |
| -------------------------- | ----------- | ---------- | --------- | --------------------- | -------- |
| `native-parsimony`, seed 1 | 26,417      | 5.89e-4    | 2018.33   | 25                    | no       |
| `native-parsimony`, seed 2 | 26,390      | 7.36e-4    | 2019.28   | 15                    | no       |
| `native-parsimony`, seed 3 | 26,415      | 7.52e-4    | 2019.02   | 5                     | yes      |
| Reference `tree.nwk`       | 26,325      | 9.28e-4    | 2019.59   | 403                   | yes      |
| IQ-TREE `fast` (benchmark) | -           | 8.23e-4    | 2019.43   | 30                    | yes      |

The first four rows come from an earlier development build: each tree built by `fn build_tree()` with the given seed, 8 threads, and maximum-likelihood branch lengths, written as full-precision Newick, then `treetime timetree --tree <tree> --alignment data/sc2/5100/aln.fasta.xz --metadata data/sc2/5100/metadata.tsv.xz --seed <seed> --jobs 8` (the reference tree with seed 1). The Fitch score is the multifurcating Fitch score over all variable sites, with `N` and gaps as missing data. The IQ-TREE row comes from the builder benchmark with the dataset's `timetree.yaml` (seed 42) and an older `timetree`.

> [!IMPORTANT]
> **Investigation required.** Repeat the comparison with the current builder and its own branch lengths. In the first table the clock filter marks 5 to 25 outliers on the built trees and 403 on the reference tree. Find whether the built trees fit the clock better or whether the filter misses outliers on them, and whether this lowers the rate of seed 1.

## Mechanism

The analysis below uses the seed-1 tree of a later development build (Fitch score 26,400; `timetree` gave 7.12e-4 and 2018.75 with 355 outliers, the reference tree 8.72e-4 and 2019.49 with 403). The built tree has other root-to-tip distances than the reference tree. The difference is present even before least-squares rerooting and clock filtering:

- **Same root split**: on both trees the least-squares root separates the clade that holds `Wuhan-Hu-1/2019` and the early lineages (538 tips on the built tree, 539 on the reference tree) from the other tips
- **Same outliers, mostly**: of the 355 outliers on the built tree and the 403 on the reference tree, 335 are outliers on both
- **Lower slope before rerooting and filtering**: both trees rooted on `Wuhan-Hu-1/2019`, with all 5100 tips, give an ordinary least-squares slope of 9.49e-4 (built) and 1.03e-3 (reference) substitutions per site and year

The built tree puts the homoplasy of the Omicron lineages on other paths. The table gives, per Nextstrain clade, the mean number of substitutions on the root-to-tip path (trees rooted on `Wuhan-Hu-1/2019`, after `timetree`) minus the Hamming distance of the tip to `Wuhan-Hu-1/2019` over A, C, G, and T sites. The Hamming distance does not depend on a tree:

| Clade              | Tips | Median date | Built | Reference | Built minus reference |
| ------------------ | ---- | ----------- | ----- | --------- | --------------------- |
| 20A                | 125  | 2020.69     | 2.2   | 0.0       | 2.3                   |
| 21J (Delta)        | 100  | 2021.67     | 4.8   | 3.4       | 1.4                   |
| 21L (Omicron BA.2) | 56   | 2022.24     | 28.3  | 12.9      | 15.4                  |
| 22F (Omicron XBB)  | 26   | 2022.99     | 31.9  | 15.4      | 16.5                  |
| 23A (Omicron XBB)  | 25   | 2023.30     | 29.5  | 16.0      | 13.4                  |
| 24A (Omicron JN.1) | 56   | 2024.16     | 37.6  | 27.0      | 10.7                  |
| 25B                | 881  | 2026.03     | 32.2  | 40.5      | -8.3                  |
| 25C                | 2457 | 2026.03     | 34.9  | 43.3      | -8.4                  |

The paths of the 2022 to 2024 Omicron tips carry 10 to 16 more substitutions on the built tree. The paths of the 4093 tips sampled after mid-2025, 80% of the dataset, carry 7 fewer on average. This lowers the slope of root-to-tip distance against date, and the least-squares root moves to an earlier date on the same root branch. In both trees the clade of the 2025 and 2026 lineages (3772 tips) attaches next to the XBB lineages inside 21L. On the reference tree its stem carries 42.5 substitutions and passes the single 23I (BA.2.86) and 23D tips; on the built tree the stem carries 26.3 substitutions, and those two tips sit elsewhere.

Every built tree is less parsimonious than the reference tree, by 65 to 92 Fitch substitutions. In the build of the first four rows, the search of seeds 1, 2, and 3 stopped after 4, 6, and 4 of its 10 SPR rounds because a round gave no gain, so the round limit does not cause the gap. The search ends in a local optimum, as on divergent data ([M-build-search-stuck-above-reference-on-divergent-data.md](M-build-search-stuck-above-reference-on-divergent-data.md)), although sc2/5100 has a mean p-distance to the consensus of only 0.002.

Collapsing the empty branches of the reference tree leaves its least-squares estimate unchanged, so the polytomies of the built tree do not cause the difference ([kb/reports/feat-tree-infer-prototype.md](../reports/feat-tree-infer-prototype.md)).

## Location

- `fn refine_mat()`: [`packages/treetime/src/build/pipeline.rs`](../../packages/treetime/src/build/pipeline.rs), the SPR and rebuild rounds that end in the local optimum

## Branch lengths of the build and maximum-likelihood branch lengths

The low rate comes from the built tree, and TreeTime's maximum-likelihood branch lengths lower it only a little. A built tree keeps the branch lengths of the build. The seed-1 tree of the development release binary of the method calibration (8 threads) gives 6.35e-4 and 2018.41 with the branch lengths of the build and 5.89e-4 and 2018.32 with the maximum-likelihood branch lengths of `treetime optimize --no-indels` that `treetime build` of that binary gave every built tree, with the same splits except 32 that the maximum-likelihood step collapses (internal branches below 1e-5 left out) and IQ-TREE log-likelihoods (`-m GTR+F -te`) of -302037.4 and -302041.7. The in-process IQ-TREE tree with seed 1 gives an even lower rate, 2.70e-4, but for another reason: its rate is already low as the library returns it ([M-build-iqtree-sc2-tree-gives-low-clock-rate.md](M-build-iqtree-sc2-tree-gives-low-clock-rate.md)).

## Impact

In the first table, the built trees with maximum-likelihood branch lengths give a clock rate 19% to 37% lower and a root 0.3 to 1.3 years earlier than with the reference tree, depending on the seed. The tree-independent slope of the Hamming distance to `Wuhan-Hu-1/2019` against date is 7.68e-4, below both ordinary least-squares slopes with the same root. It is unknown which estimate is closer to the truth.

## Fix

> [!IMPORTANT]
> **Decision required.** The built tree misses the acceptance range for sc2/5100 dating with the default rerooting. Options, each needs a user decision:
>
> - Close the parsimony gap of the search on low-divergence data (stronger perturbation such as a ratchet, more starts), and accept when the built tree reaches the reference score and its dating falls in the range
> - Choose among equally parsimonious placements by sampling date, as listed in the open research questions of [kb/proposals/native-parsimony-tree-builder.md](../proposals/native-parsimony-tree-builder.md)
> - Change the acceptance range, with simulations with known dates and rates that compare the built tree, the true topology, and an IQ-TREE tree, because the true rate of sc2/5100 is unknown
