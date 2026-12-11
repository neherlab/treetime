# Tree building: methods and branch lengths

TreeTime v1 builds a tree from the alignment in `treetime build`, and in `timetree`, `ancestral`, `homoplasy`, and `optimize` with `--build-tree`. It offers five methods, and every build names its method with `--tree-builder`. The named method runs on every alignment: nothing checks first whether the alignment suits the method. A built tree keeps the root and the branch lengths that the method returns. The dating accuracy of each method on nine real datasets, below, guides the choice of a method. A reader needs these choices to trust a date that `timetree` estimates on a built tree.

## Methods

| Method             | Implementation                                                                                                                                                                                                                                                         | Presets                                                                                                                                                                                             |
| ------------------ | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `native-parsimony` | TreeTime: places the samples one by one at their most parsimonious position by Fitch's algorithm <a id="cite-1"></a>[Fitch 1971](https://doi.org/10.1093/sysbio/20.4.406) [[1](#ref-1)], then refines the tree by <a id="gloss-use-1"></a>SPR <sup>[1](#gloss-1)</sup> | `default`: random order, exact placement, Fitch refresh, exhaustive SPR, radius-3 rebuilds, rounds until no gain with a limit of 10                                                                 |
| `native-nj`        | TreeTime: neighbor joining <a id="cite-2"></a>[Saitou and Nei 1987](https://doi.org/10.1093/oxfordjournals.molbev.a040454) [[2](#ref-2)] on Jukes-Cantor distances, then the refinement of `native-parsimony`                                                          | `default`: `top_hits` = round(sqrt(n)), then the refinement of `native-parsimony`                                                                                                                   |
| `cmaple`           | CMAPLE <a id="cite-3"></a>[Ly-Trong et al. 2024](https://doi.org/10.1093/molbev/msae134) [[3](#ref-3)], linked in process                                                                                                                                              | `default`: GTR                                                                                                                                                                                      |
| `iqtree`           | IQ-TREE <a id="cite-4"></a>[Minh et al. 2020](https://doi.org/10.1093/molbev/msaa015) [[4](#ref-4)]; <a id="cite-5"></a>[Wong et al. 2025](https://doi.org/10.32942/x2p62n) [[5](#ref-5)], linked in process                                                           | `fast` (default): GTR, `-ninit 2 -n 2 --epsilon 0.05`, the defaults of `augur tree`; `thorough`: GTR, `-ninit 10 -n 4`, the Nextstrain SARS-CoV-2 settings; `full`: IQ-TREE's own defaults with GTR |
| `fasttree`         | FastTree 2 <a id="cite-6a"></a>[Price et al. 2010](https://doi.org/10.1371/journal.pone.0009490) [[6](#ref-6)], linked in process                                                                                                                                      | `default`: Jukes-Cantor with 20 <a id="gloss-use-2"></a>CAT <sup>[2](#gloss-2)</sup> rate categories, no support values (augur's `-nt -nosupport`)                                                  |

The libraries come from the archives of the `build_phylo` release `phylo-1-2026-12-10_16-59-31`, which pins each upstream source at a commit after its last release:

- IQ-TREE 3.1.4 (2026-09-10) plus three commits, at `6100a5f` [[src](https://github.com/iqtree/iqtree3/tree/6100a5f08984fc48224a1209f9702cc19f46303f)]; the in-process entry is `build_tree()` of its C interface [[src](https://github.com/iqtree/iqtree3/blob/6100a5f08984fc48224a1209f9702cc19f46303f/main/libiqtree_fun.h)]
- CMAPLE 2.0.0 (2026-05-01) plus four commits, at `6942674` [[src](https://github.com/iqtree/cmaple/tree/6942674807f2e3d5471360cdf0ff19aa13314293)], the merge of iqtree/cmaple#53, which orders the less informative sequences of the output by the seed
- FastTree 2.2.0 (tag of 2025-06-02) plus three commits, at `a780aa4` [[src](https://github.com/morgannprice/fasttree/tree/a780aa4f6a18791ea76c04afaf37aafe43e51d59)]; its nucleotide defaults are set in the option globals of `FastTree.c` [[src](https://github.com/morgannprice/fasttree/blob/a780aa4f6a18791ea76c04afaf37aafe43e51d59/FastTree.c#L822-L897)]

`--tree-builder-params` sets single parameters on top of a preset. The methods of the libraries exist only in builds of TreeTime that link their archives; the error messages consider only the methods that the build offers. The native methods ship as benchmarked; improvements of their search are out of scope of this decision ([kb/issues/M-build-native-parsimony-sc2-tree-gives-low-clock-rate.md](../issues/M-build-native-parsimony-sc2-tree-gives-low-clock-rate.md)).

## Dating accuracy on nine datasets

Each dataset of `data/` below was built with each method (seed 1, the default preset, 8 threads, one x86_64 host) and dated by `timetree` with the dataset's configuration. The reference tree `tree.nwk` of the dataset was given maximum-likelihood branch lengths without the indel term (`treetime optimize --no-merge-shared-mutations --no-hoist-reversions --no-indels`) and dated the same way. Each cell is the absolute relative error of the clock rate and the absolute error of the root date in years against the dated reference; a build or dating that failed or ran longer than 30 minutes shows its failure. The built trees of this table also passed through that branch-length step (a development release binary that still had the step); the effect of the step on the dates is not measured ([kb/issues/N-build-dating-without-branch-length-step-unmeasured.md](../issues/N-build-dating-without-branch-length-step-unmeasured.md)).

| Dataset (mean / max p-distance)      | `native-parsimony` | `native-nj`  | `cmaple`     | `iqtree` `fast` | `fasttree`   |
| ------------------------------------ | ------------------ | ------------ | ------------ | --------------- | ------------ |
| mpox/clade-ii/2000 (7.6e-5 / 0.0035) | 0.012 / 0.09       | 0.005 / 0.11 | exit 1       | over 30 min     | over 30 min  |
| ebola/362 (0.00062 / 0.0019)         | 0.013 / 0.02       | 0.023 / 0.02 | 0.028 / 0.03 | 0.004 / 0.01    | 0.000 / 0.02 |
| sc2/5100 (0.00199 / 0.0065)          | 0.303 / 0.86       | 0.123 / 0.42 | 0.487 / 0.65 | 0.134 / 0.49    | over 30 min  |
| zika/86 (0.00203 / 0.0037)           | 0.012 / 0.03       | 0.012 / 0.03 | 0.020 / 0.02 | 0.001 / 0.04    | 0.012 / 0.01 |
| rsv/a/2000 (0.0136 / 0.063)          | 0.001 / 0.04       | 0.005 / 0.15 | 0.043 / 1.32 | 0.001 / 0.02    | 0.119 / 22.2 |
| flu/h3n2/500 (0.0222 / 0.115)        | 0.019 / 0.10       | 0.007 / 0.04 | 0.007 / 0.04 | 0.007 / 0.04    | 0.007 / 0.04 |
| dengue/2000 (0.0494 / 0.181)         | 0.006 / 1.13       | 0.003 / 0.13 | over 30 min  | 0.002 / 0.32    | 0.000 / 0.24 |
| lassa/L/500 (0.121 / 0.301)          | 1.84 / 549         | 0.27 / 269   | over 30 min  | 0.023 / 16.7    | 0.124 / 86.1 |
| tb/149 (0.128 / 0.181)               | 0.005 / 0.96       | 0.004 / 0.91 | 0.241 / 29.1 | 0.003 / 0.34    | 0.001 / 0.40 |

The column header gives the mean and the maximum p-distance of the sequences to the consensus of the alignment, the fraction of the A/C/G/T sites at which a sequence differs from the most frequent of A, C, G, and T in the column. Several reference trees are themselves IQ-TREE trees, which favors `iqtree`. The `sc2/5100` cell of `iqtree` is the median over the seeds 1 to 3: one seed in three gives a tree with a third of the clock rate ([kb/issues/M-build-iqtree-sc2-tree-gives-low-clock-rate.md](../issues/M-build-iqtree-sc2-tree-gives-low-clock-rate.md)). The cells of the other methods come from one seed. `cmaple` stops with exit 1 on `mpox/clade-ii/2000`, because its archive rejects a run of `N` or gaps longer than 32,767 sites ([kb/issues/M-build-cmaple-rejects-missing-data-runs-over-32767-sites.md](../issues/M-build-cmaple-rejects-missing-data-runs-over-32767-sites.md)).

## No check of the alignment against the method

TreeTime does not measure the divergence of the alignment or refuse a method on it, because the measured failures above do not follow the divergence:

- `native-parsimony` misdates `sc2/5100` but dates `zika/86`, `rsv/a/2000`, and `flu/h3n2/500` well, which diverge more; every native method fails `lassa/L/500` and passes `tb/149`, which diverges more
- the first failure of `fasttree` is a run longer than 30 minutes on `sc2/5100`, which depends on the number of sequences, the host, and the threads, while `fasttree` dates `zika/86`, `flu/h3n2/500`, `dengue/2000`, and `tb/149` well
- a share of sites depends on the form of the alignment: `tb/149` holds only its 216 variable sites and measures a mean p-distance of 0.128, while the whole genome of the same samples would measure about 6e-6, and on a gene of 1,500 sites three differences already give 0.002
- one sequence decides the maximum: one outgroup, partial genome, or misaligned sample raises it for the whole alignment
- the calibration judges dating accuracy, while `build`, `ancestral`, `homoplasy`, and `optimize` date nothing

## Branch lengths and root of a built tree

A built tree keeps the branch lengths that the method returns: maximum-likelihood lengths under the model of the method for `cmaple`, `iqtree`, and `fasttree`, and for the native methods the number of mutations on the branch divided by the alignment length, without a correction for multiple hits (`fn mat_to_tree()` in `packages/treetime/src/build/pipeline.rs`). `timetree` in its default `--branch-length-mode auto` re-estimates the branch lengths from the alignment when no branch is longer than 0.1 (`AUTO_MARGINAL_MAX_BRANCH_LENGTH` in `packages/app-commands/src/commands/timetree/branch_length_mode.rs`); `ancestral` and `homoplasy` use the branch lengths as they are; `treetime optimize --build-tree` gives the built tree TreeTime's maximum-likelihood branch lengths with all settings of `optimize`.

The built tree keeps the root that the method returns. `timetree` reroots it as any input tree; `ancestral`, `homoplasy`, `optimize`, and `treetime build` use or write it as it is. `--keep-root` with `--build-tree` is an argument error.

## Reproducibility

The same alignment, parameters, seed, and number of threads give the same tree with every method except `iqtree`, whose search can give another tree on a rerun. With one seed, `iqtree` `fast` gives a `sc2/5100` tree that `timetree` dates with a clock rate of 2.6e-4 to 3.0e-4 (reference 9.28e-4) for about one seed in three, in process and as the standalone binary.

> [!WARNING]
> **Needs review.** The archives document that FastTree with more than one thread can give another tree on each call (`include/tt_build.h` of build_phylo, `THREADS_CHANGE_TREE` in its `scripts/main`), so the statement holds for `fasttree` only with one thread ([kb/issues/N-build-fasttree-reproducibility-claim-wrong-with-threads.md](../issues/N-build-fasttree-reproducibility-claim-wrong-with-threads.md)).

## Differences from v0

TreeTime 0.x built a tree when `--tree` was missing in `timetree`, `ancestral`, `homoplasy`, and `clock`, by running external programs in turn: IQ-TREE with `-ninit 2 -n 2 -me 0.05 -nt 2 -m HKY`, then FastTree `-nt`, then RAxML, without rerooting the result (`fn tree_inference()` in `packages/legacy/treetime/treetime/utils.py`, `fn assure_tree()` in `packages/legacy/treetime/treetime/wrappers.py`). v1 differs as follows:

- Building is explicit: `--build-tree`, or the `treetime build` command
- The methods run in process; IQ-TREE uses GTR in place of HKY, with the settings of `augur tree`
- The user names the method with `--tree-builder`; no method is chosen by default
- The built tree keeps the branch lengths of the method, as in v0

## Glossary

1. <a id="gloss-1"></a> **SPR (subtree pruning and regrafting).** A tree rearrangement that cuts a subtree from the tree and attaches it to another branch; the refinement keeps a move when it lowers the parsimony score. [↩](#gloss-use-1)
2. <a id="gloss-2"></a> **CAT rate categories.** FastTree's approximation of rate variation across sites: it estimates a rate of evolution for each site and groups the sites into a fixed number of rate categories (<a id="cite-6b"></a>[Price et al. 2010](https://doi.org/10.1371/journal.pone.0009490) [[6](#ref-6)]). [↩](#gloss-use-2)

## References

1. <a id="ref-1"></a> Fitch, W. M. 1971. "Toward Defining the Course of Evolution: Minimum Change for a Specific Tree Topology." _Systematic Zoology_ 20:406-416. https://doi.org/10.1093/sysbio/20.4.406 [↩](#cite-1)
2. <a id="ref-2"></a> Saitou, N., and M. Nei. 1987. "The Neighbor-Joining Method: A New Method for Reconstructing Phylogenetic Trees." _Molecular Biology and Evolution_ 4:406-425. https://doi.org/10.1093/oxfordjournals.molbev.a040454 [↩](#cite-2)
3. <a id="ref-3"></a> Ly-Trong, Nhan, Chris Bielow, Nicola De Maio, and Bui Quang Minh. 2024. "CMAPLE: Efficient Phylogenetic Inference in the Pandemic Era." _Molecular Biology and Evolution_ 41:msae134. https://doi.org/10.1093/molbev/msae134 [↩](#cite-3)
4. <a id="ref-4"></a> Minh, Bui Quang, Heiko A. Schmidt, Olga Chernomor, et al. 2020. "IQ-TREE 2: New Models and Efficient Methods for Phylogenetic Inference in the Genomic Era." _Molecular Biology and Evolution_ 37:1530-1534. https://doi.org/10.1093/molbev/msaa015 [↩](#cite-4)
5. <a id="ref-5"></a> Wong, Thomas, Nhan Ly-Trong, Huaiyan Ren, et al. 2025. "IQ-TREE 3: Phylogenomic Inference Software Using Complex Evolutionary Models." _EcoEvoRxiv_. https://doi.org/10.32942/x2p62n [↩](#cite-5)
6. <a id="ref-6"></a> Price, Morgan N., Paramvir S. Dehal, and Adam P. Arkin. 2010. "FastTree 2: Approximately Maximum-Likelihood Trees for Large Alignments." _PLoS ONE_ 5:e9490. https://doi.org/10.1371/journal.pone.0009490 [↩¹](#cite-6a) [↩²](#cite-6b)
