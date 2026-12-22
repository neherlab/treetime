# Tree building: methods beyond the first five

[kb/decisions/tree-building-methods.md](../decisions/tree-building-methods.md) records eight methods. The survey below compares the alternatives to the first five and explains the choices of `raxml8`, `raxml-ng` and `veryfasttree`. The upstream benchmarks used one seed per cell.


> [!IMPORTANT]
> **Investigation required.** Check whether the survey results hold for the linked libraries and how the methods affect dating. The available methods depend on which archives the build includes.

- **Deferred**: the site rates and the polytomy output of CMAPLE 2, which need a new release of the library archives
- **Recorded, not selected**: Delphy (first candidate for a dating-aware search), FastME 2, BIONJ and RapidNJ, PhyML 3, BEAST and MrBayes, placement tools, Gubbins, and the tools of the watch list below
- **Open measurements**: the dating accuracy of the three methods ([kb/issues/N-build-new-methods-dating-accuracy-unmeasured.md](../issues/N-build-new-methods-dating-accuracy-unmeasured.md)) and the effect of a search that ignores the sample dates ([kb/issues/M-build-tree-search-ignores-sample-dates.md](../issues/M-build-tree-search-ignores-sample-dates.md))

## Popularity of the candidates

Fetched Thu 10 Dec 2026. "Cites" is the OpenAlex citation count of the paper (two papers: both counts), followed in brackets by the citations received in 2021 and in 2026; `-` means none or not applicable.

| Method                    | Cites (2021 / 2026)             | Bioconda downloads | GitHub stars | Status                                    |
| ------------------------- | ------------------------------- | ------------------ | ------------ | ----------------------------------------- |
| IQ-TREE 1+2+3             | 46,597 (3,963 / 11,345)         | 1,223,423          | 184          | Existing                                  |
| FastTree 2                | 15,324 (1,514 / 1,824)          | 1,836,793          | 48           | Existing                                  |
| MAPLE / CMAPLE            | 88 / 14 (- / 32, 9)             | - / 2,729          | 67 / 12      | Existing                                  |
| RAxML 8                   | 33,820 (3,908 / 2,555)          | 1,721,540          | 352          | Selected (`raxml8`)                       |
| RAxML-NG                  | 4,614 (488 / 914)               | 134,005            | 482          | Selected (`raxml-ng`)                     |
| VeryFastTree (2020, 2024) | 101 + 27 (4 / 38)               | 38,450             | 149          | Selected (`veryfasttree`)                 |
| PhyML 3 (+2003)           | 19,714 + 18,265 (1,666 / 1,583) | 125,335            | 200          | Not selected                              |
| MrBayes 3.2               | 30,575 (2,738 / 3,205)          | 36,759             | 280          | Not selected                              |
| BEAST 1.10 / 2 / 2.5 / X  | 15,933 (1,904 / 2,072)          | 97,705             | 250 / 287    | Not selected                              |
| Delphy (2026)             | 15 (- / 11)                     | 4,487              | 65           | First candidate for a dating-aware search |
| FastME 2.0 (+2002)        | 1,935 + 525 (202 / 330)         | 76,190             | -            | Skipped                                   |
| NJ / BIONJ                | 66,765 / 2,061                  | -                  | -            | Existing / skipped                        |
| RapidNJ / DecentTree      | 218 / 15                        | 36,839 / 677       | 21 / 17      | Skipped                                   |
| UShER / matOptimize       | 432 / 43                        | 301,240            | 141          | Upgrade of the native builder             |
| pplacer / EPA-ng          | 1,141 / 733                     | 236,239 / 92,362   | - / 94       | Backbone only                             |
| Gubbins                   | 2,880                           | 118,495            | -            | Recombination wrapper                     |
| Phyloformer / NeuralNJ    | 64 / 7                          | -                  | -            | Watch                                     |

Note. Bioconda totals include installs of continuous-integration jobs. nf-core has modules for IQ-TREE, FastTree, RAxML-NG, RapidNJ, FastME, CMAPLE, EPA-ng, and Gubbins. `augur tree --method` offers `fasttree`, `raxml` (RAxML 8), and `iqtree`.

## Selected methods

### RAxML-NG (`raxml-ng`)

RAxML-NG <a id="cite-1"></a>[Kozlov et al. 2019](https://doi.org/10.1093/bioinformatics/btz305) [[1](#ref-1)] is the successor of RAxML with a <a id="gloss-use-1"></a>SPR <sup>[1](#gloss-1)</sup> maximum-likelihood search. Its adaptive mode predicts how hard a dataset is and sets the effort of the search from that prediction <a id="cite-2"></a>[Togkousidis et al. 2023](https://doi.org/10.1093/molbev/msad227) [[2](#ref-2)]. The next major release adds model selection, a fast mode with early stopping, and learned branch support, and its preprint reports a 65 times shorter inference time than RAxML-NG 1.2 with little or no accuracy loss <a id="cite-3a"></a>[Kozlov et al. 2026](https://doi.org/10.64898/2026.09.09.750097) [[3](#ref-3)]. Only the abstract of this preprint was readable. The license is AGPL-3.0 [[src](https://github.com/amkozlov/raxml-ng/blob/c6e3e1f42597d9b167de1d887050df2994c9207b/LICENSE.txt?plain=1#L1-L2)].

- **Local evidence** (RAxML-NG 2.0.4 at `c6e3e1f`, `GTR+G`, seed 1): `data/zika/86` takes 12 s with 4 threads (score -20634.73). `data/flu/h3n2/500` takes 119 to 267 s with 4 to 8 threads and scores -12752.69 under IQ-TREE scoring. The survey recorded a tie with IQ-TREE's full search on local benchmarks; the result files are not in the repository
- **Threads**: the trees are byte-identical with 1, 4, and 8 threads on `data/zika/86`, and with 4 and 8 threads on `data/flu/h3n2/500`. This is no general guarantee: <a id="cite-4"></a>[Stelz et al. 2026](https://doi.org/10.1093/bioinformatics/btag044) [[4](#ref-4)] found that varying the degree of parallelism diverged the tree searches of maximum-likelihood tools for over 31% of 10,179 empirical datasets, and that 8% of the diverging datasets gave trees that were statistically worse than the best known tree (AU test, P < 0.05). They built a bit-reproducible variant of RAxML-NG
- **Limit**: on `data/rsv/a/2000`, `--tree pars{1}` ran longer than 34 minutes, with model optimization finished after 11 minutes and the first SPR round still running
- **Accuracy elsewhere**: <a id="cite-5"></a>[Young et al. 2022](https://doi.org/10.3390/v14040774) [[5](#ref-5)] found the branch lengths and pairwise distances of simulated viral data most accurate from RAxML-NG, with similar topological accuracy for FastTree 2, IQ-TREE, RAxML-NG, and PhyML

### RAxML 8 (`raxml8`)

RAxML 8 <a id="cite-6"></a>[Stamatakis 2014](https://doi.org/10.1093/bioinformatics/btu033) [[6](#ref-6)] is the program that `augur tree --method raxml` runs with `-f d -m GTRCAT -c 25 -p 235813` [[src](https://github.com/nextstrain/augur/blob/0d287496eed3816f94d674f5a08201273f479487/augur/tree.py#L29-L46)] and that TreeTime 0.x ran as its third choice with the same settings plus `-T 2` (`fn build_newick_raxml()` [`packages/legacy/treetime/treetime/utils.py#L469-L478`](../../packages/legacy/treetime/treetime/utils.py#L469-L478)). The selection gives these settings in v1. The license is GPL-2.0-or-later [[src](https://github.com/stamatak/standard-RAxML/blob/36ec36110631c34692abcd4f24ca7b3e2fea742a/axml.c#L11-L14)].

- **Local evidence** (RAxML 8.2.13 plus 8 commits, at `36ec361`, commit of Tue 4 Mar 2025): `data/zika/86` takes 7 s with 1 thread. `data/flu/h3n2/500` takes 63 s with 1 thread and 22 s with 4 threads (SSE3 kernel, score -12752.76 both). On `data/rsv/a/2000` with 8 threads, it takes 3,577 s and reaches -334671.25, the best score of the tools probed there (CMAPLE without site rates -336156.36, FastTree with 4 threads -335465.68)
- **Kernel**: the AVX2 build is 1.29 times faster than the SSE3 build on `data/flu/h3n2/500` and returns a slightly different tree ([kb/issues/N-build-library-archives-built-without-avx2.md](../issues/N-build-library-archives-built-without-avx2.md))
- **Limit**: with the SSE3 kernel and 1 thread, `data/rsv/a/2000` was stopped after more than 6,540 s

### VeryFastTree (`veryfasttree`)

VeryFastTree reimplements FastTree 2 with parallelization and vectorization. The first paper reports a tree of 330,000 sequences in 4.5 hours on one server, 3.5 times faster than the best parallel FastTree 2 run <a id="cite-7"></a>[Piñeiro, Abuín, and Pichel 2020](https://doi.org/10.1093/bioinformatics/btaa582) [[7](#ref-7)]. Version 4 parallelizes tree traversals including SPR moves, and built a tree of one million sequences in 36 hours in single precision <a id="cite-8"></a>[Piñeiro and Pichel 2024](https://doi.org/10.1093/gigascience/giae055) [[8](#ref-8)]. The license is GPL-3.0 [[src](https://github.com/citiususc/veryfasttree/blob/518a3b57f46f84671a515587434d88011512e4a3/LICENSE?plain=1#L14-L15)].

Local comparison of VeryFastTree 4.0.5 (`518a3b5`, `-double-precision -nt -nosupport -seed 1`) with FastTree 2.2.0, scored with IQ-TREE 3.1.4 `-m GTR+G4 -te`:

| Dataset        | Threads | VeryFastTree      | FastTree 2.2.0    | Speed-up | Log-likelihood of VeryFastTree relative to FastTree |
| -------------- | ------- | ----------------- | ----------------- | -------- | --------------------------------------------------- |
| `flu/h3n2/500` | 1       | 4 s, -12762.20    | 5 s, -12759.24    | 1.25     | -2.96                                               |
| `flu/h3n2/500` | 4       | 3 s, -12760.50    | 3 s, -12759.23    | 1.00     | -1.27                                               |
| `rsv/a/2000`   | 1       | 225 s, -335990.08 | 311 s, -335479.52 | 1.38     | -510.56                                             |
| `rsv/a/2000`   | 4       | 136 s, -335564.90 | 206 s, -335465.68 | 1.51     | -99.22                                              |

VeryFastTree is faster on `rsv/a/2000` at both thread counts, and its log-likelihood is lower in every row. With 8 threads it takes 2 s on `flu/h3n2/500` and 119 s on `rsv/a/2000`. Its kernel choice depends on how the program was compiled ([kb/issues/N-build-library-archives-built-without-avx2.md](../issues/N-build-library-archives-built-without-avx2.md)), and its CLI11 parser bugs and option interactions are tracked in [kb/issues/M-build-veryfasttree-parser-bugs-and-interactions.md](../issues/M-build-veryfasttree-parser-bugs-and-interactions.md).

## Deferred

- **Site rates of CMAPLE 2**: rate variation among sites (`MATRIX`) raised the score of the `data/rsv/a/2000` tree by 955 log-likelihood units (scores `NONE` -336056.41 in 203 s, `SCALAR` -335634.48 in 413 s, `MATRIX` -335100.93 in 366 s, fixed-topology scores of RAxML-NG `GTR+G`). The largest gain on the other datasets is 1.1 (`SCALAR` on `data/flu/h3n2/500`); the scores of `NONE`, `SCALAR`, and `MATRIX` are -20645.75, -20645.75, and -20647.40 on `data/zika/86`, and -12753.38, -12752.29, and -12756.34 on `data/flu/h3n2/500`. CMAPLE 2.0.0 offers the feature, and the published archives cannot change, so it waits for the next release of the library archives
- **Polytomies of CMAPLE 2**: the multifurcating tree output waits for the same release. The design of both CMAPLE 2 additions is recorded in [kb/issues/N-build-cmaple-site-rates-and-polytomies-deferred.md](../issues/N-build-cmaple-site-rates-and-polytomies-deferred.md)
- **Existing archive fixes and header split**: IQ-TREE fixed model values and notices, SPRNG null stream checks, FastTree `ftStop` and empty-trim fixes, and per-library headers for CMAPLE, IQ-TREE, and FastTree wait for the next release in [kb/issues/N-build-deferred-archive-fixes-and-header-split.md](../issues/N-build-deferred-archive-fixes-and-header-split.md).

## Recorded, not selected

| Method                            | Reason                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                       |
| --------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| Delphy                            | Joint Bayesian estimation of the tree and the dates, MIT license, builds for WebAssembly, 2 to 3 orders of magnitude faster than BEAST on low-diversity data <a id="cite-9"></a>[Varilly et al. 2026](https://doi.org/10.1038/s41586-026-11012-6) [[9](#ref-9)]. It is a dating method, so it changes the dating step and not only the tree builder. Its only benchmarks are the authors'. First candidate of [kb/issues/M-build-tree-search-ignores-sample-dates.md](../issues/M-build-tree-search-ignores-sample-dates.md), which holds the benchmark plan and the open decision on how it enters TreeTime |
| FastME 2                          | Balanced-minimum-evolution search with SPR moves, consistent in theory <a id="cite-10"></a>[Lefort, Desper, and Gascuel 2015](https://doi.org/10.1093/molbev/msv150) [[10](#ref-10)]; <a id="cite-11"></a>[Bordewich et al. 2009](https://doi.org/10.1109/tcbb.2008.37) [[11](#ref-11)]. Skipped: its trees score lower than maximum-likelihood trees, its memory grows with the square of the number of tips (the survey estimated a web limit of about 6,000 tips, not measured), and its source calls `Exit()` more than 100 times, which ends the process. No local benchmark exists                     |
| BIONJ and RapidNJ                 | Skipped: the quadratic distance matrix remains                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                               |
| IQ-TREE thread-count check        | Skipped: the user guide ([`docs/en/guide/commands.md`](../../docs/en/guide/commands.md#parameters), section "Parameters") already states that `iqtree` can give another tree on a rerun                                                                                                                                                                                                                                                                                                                                                                                                                      |
| MAPLE sequencing-error models     | Python only, in <a id="cite-12"></a>[De Maio et al. 2023](https://doi.org/10.1038/s41588-023-01368-0) [[12](#ref-12)]; CMAPLE <a id="cite-13"></a>[Ly-Trong et al. 2024](https://doi.org/10.1093/molbev/msae134) [[13](#ref-13)] has no counterpart                                                                                                                                                                                                                                                                                                                                                          |
| PhyML 3                           | Overlaps IQ-TREE and RAxML-NG, with scaling failures on large input. A comparison of RAxML, PhyML, IQ-TREE, and FastTree on 19 empirical phylogenomic datasets is <a id="cite-14"></a>[Zhou et al. 2018](https://doi.org/10.1093/molbev/msx302) [[14](#ref-14)]                                                                                                                                                                                                                                                                                                                                              |
| BEAST and MrBayes                 | Hours to weeks of run time                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                   |
| Placement tools (pplacer, EPA-ng) | Need a backbone tree                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         |
| UShER and matOptimize             | An upgrade of the native builder, not a new method: [kb/issues/M-build-no-incremental-placement-onto-a-saved-tree.md](../issues/M-build-no-incremental-placement-onto-a-saved-tree.md). matOptimize compared with de novo and maximum-likelihood tools in <a id="cite-15"></a>[Kramer et al. 2023](https://doi.org/10.1093/sysbio/syad031) [[15](#ref-15)]                                                                                                                                                                                                                                                   |
| Gubbins                           | A wrapper for recombination, <a id="cite-16"></a>[Croucher et al. 2015](https://doi.org/10.1093/nar/gku1196) [[16](#ref-16)], not a tree search                                                                                                                                                                                                                                                                                                                                                                                                                                                              |

PhyloSmew, a benchmark of FastTree 2, IQ-TREE 2, and RAxML-NG on simulated and empirical alignments, found that all three perform poorly on quantifiably difficult alignments, so that the faster FastTree 2 is an acceptable choice there <a id="cite-17"></a>[Höhler et al. 2024](https://doi.org/10.1093/bioadv/vbaf300) [[17](#ref-17)].

## Watch list

- RAxML-NG 2 with learned branch support <a id="cite-3b"></a>[Kozlov et al. 2026](https://doi.org/10.64898/2026.09.09.750097) [[3](#ref-3)], once its full text is readable
- Parallel balanced-minimum-evolution search (scikit-bio) and VecME
- larch, the history DAG of trees
- Variational Bayesian inference (VINE)
- Maximum-likelihood models for nucleotides at CPU scale
- Time-aware maximum-likelihood search, and the effect of a fixed topology on dating <a id="cite-18"></a>[Fourment et al. 2026](https://doi.org/10.1093/sysbio/syag069) [[18](#ref-18)] ([kb/issues/M-build-tree-search-ignores-sample-dates.md](../issues/M-build-tree-search-ignores-sample-dates.md))
- ChronAeon, a tree-free clock
- Phyloformer <a id="cite-19"></a>[Nesterenko et al. 2025](https://doi.org/10.1093/molbev/msaf051) [[19](#ref-19)] and NeuralNJ, which need a GPU and were evaluated on protein models, not on nucleotide outbreak data
- viral_usher <a id="cite-20"></a>[Hinrichs et al. 2026](https://doi.org/10.64898/2026.09.10.750728) [[20](#ref-20)], a pipeline on UShER

## Gaps

- No local benchmark of FastME or Delphy exists
- The full text of the RAxML-NG 2 preprint was not readable
- The probes ran on upstream program builds, one seed per cell. The dating accuracy of the selected methods is not measured ([kb/issues/N-build-new-methods-dating-accuracy-unmeasured.md](../issues/N-build-new-methods-dating-accuracy-unmeasured.md)), and archive cancel bounds, LTO timings, upstream parity sweeps, and `pthreads` failure-recovery checks remain deferred ([kb/issues/N-build-raxml-veryfasttree-archive-checks-deferred.md](../issues/N-build-raxml-veryfasttree-archive-checks-deferred.md))
- Bioconda totals include installs of continuous-integration jobs

## Glossary

1. <a id="gloss-1"></a> **SPR (subtree pruning and regrafting).** A tree rearrangement that cuts a subtree from the tree and attaches it to another branch. A maximum-likelihood search keeps a move when it raises the likelihood. [↩](#gloss-use-1)

## References

1. <a id="ref-1"></a> Kozlov, Alexey M., Diego Darriba, Tomáš Flouri, Benoit Morel, and Alexandros Stamatakis. 2019. "RAxML-NG: A Fast, Scalable and User-Friendly Tool for Maximum Likelihood Phylogenetic Inference." _Bioinformatics_ 35:4453-4455. https://doi.org/10.1093/bioinformatics/btz305 [↩](#cite-1)
2. <a id="ref-2"></a> Togkousidis, Anastasis, Oleksiy M. Kozlov, Julia Haag, Dimitri Höhler, and Alexandros Stamatakis. 2023. "Adaptive RAxML-NG: Accelerating Phylogenetic Inference under Maximum Likelihood Using Dataset Difficulty." _Molecular Biology and Evolution_ 40:msad227. https://doi.org/10.1093/molbev/msad227 [↩](#cite-2)
3. <a id="ref-3"></a> Kozlov, Oleksiy M., Anastasis Togkousidis, Christoph Stelz, Dimitri Höhler, Julius Wiegert, and Alexandros Stamatakis. 2026. "RAxML-NG 2: Automatic Model Selection, Novel Tree Search Heuristics, and Fast Branch Support Metrics." _bioRxiv_. https://doi.org/10.64898/2026.09.09.750097 [↩¹](#cite-3a) [↩²](#cite-3b)
4. <a id="ref-4"></a> Stelz, Christoph, Lukas Hübner, and Alexandros Stamatakis. 2026. "Bit-Reproducible Parallel Phylogenetic Tree Inference." _Bioinformatics_ 42:btag044. https://doi.org/10.1093/bioinformatics/btag044 [↩](#cite-4)
5. <a id="ref-5"></a> Young, Colin, Sarah Meng, and Niema Moshiri. 2022. "An Evaluation of Phylogenetic Workflows in Viral Molecular Epidemiology." _Viruses_ 14:774. https://doi.org/10.3390/v14040774 [↩](#cite-5)
6. <a id="ref-6"></a> Stamatakis, Alexandros. 2014. "RAxML Version 8: A Tool for Phylogenetic Analysis and Post-Analysis of Large Phylogenies." _Bioinformatics_ 30:1312-1313. https://doi.org/10.1093/bioinformatics/btu033 [↩](#cite-6)
7. <a id="ref-7"></a> Piñeiro, César, José M. Abuín, and Juan C. Pichel. 2020. "Very Fast Tree: Speeding up the Estimation of Phylogenies for Large Alignments through Parallelization and Vectorization Strategies." _Bioinformatics_ 36:4658-4659. https://doi.org/10.1093/bioinformatics/btaa582 [↩](#cite-7)
8. <a id="ref-8"></a> Piñeiro, César, and Juan C. Pichel. 2024. "Efficient Phylogenetic Tree Inference for Massive Taxonomic Datasets: Harnessing the Power of a Server to Analyze 1 Million Taxa." _GigaScience_ 13:giae055. https://doi.org/10.1093/gigascience/giae055 [↩](#cite-8)
9. <a id="ref-9"></a> Varilly, Patrick, Mark Schifferli, Katherine Yang, et al. 2026. "Scalable Near-Real-Time Bayesian Phylogenetics for Outbreaks with Delphy." _Nature_ 658:747-756. https://doi.org/10.1038/s41586-026-11012-6 [↩](#cite-9)
10. <a id="ref-10"></a> Lefort, Vincent, Richard Desper, and Olivier Gascuel. 2015. "FastME 2.0: A Comprehensive, Accurate, and Fast Distance-Based Phylogeny Inference Program." _Molecular Biology and Evolution_ 32:2798-2800. https://doi.org/10.1093/molbev/msv150 [↩](#cite-10)
11. <a id="ref-11"></a> Bordewich, Magnus, Olivier Gascuel, Katharina T. Huber, and Vincent Moulton. 2009. "Consistency of Topological Moves Based on the Balanced Minimum Evolution Principle of Phylogenetic Inference." _IEEE/ACM Transactions on Computational Biology and Bioinformatics_ 6:110-117. https://doi.org/10.1109/tcbb.2008.37 [↩](#cite-11)
12. <a id="ref-12"></a> De Maio, Nicola, Prabhav Kalaghatgi, Yatish Turakhia, Russell Corbett-Detig, Bui Quang Minh, and Nick Goldman. 2023. "Maximum Likelihood Pandemic-Scale Phylogenetics." _Nature Genetics_ 55:746-752. https://doi.org/10.1038/s41588-023-01368-0 [↩](#cite-12)
13. <a id="ref-13"></a> Ly-Trong, Nhan, Chris Bielow, Nicola De Maio, and Bui Quang Minh. 2024. "CMAPLE: Efficient Phylogenetic Inference in the Pandemic Era." _Molecular Biology and Evolution_ 41:msae134. https://doi.org/10.1093/molbev/msae134 [↩](#cite-13)
14. <a id="ref-14"></a> Zhou, Xiaofan, Xing-Xing Shen, Chris Todd Hittinger, and Antonis Rokas. 2018. "Evaluating Fast Maximum Likelihood-Based Phylogenetic Programs Using Empirical Phylogenomic Data Sets." _Molecular Biology and Evolution_ 35:486-503. https://doi.org/10.1093/molbev/msx302 [↩](#cite-14)
15. <a id="ref-15"></a> Kramer, Alexander M., Bryan Thornlow, Cheng Ye, et al. 2023. "Online Phylogenetics with matOptimize Produces Equivalent Trees and Is Dramatically More Efficient for Large SARS-CoV-2 Phylogenies than de Novo and Maximum-Likelihood Implementations." _Systematic Biology_ 72:1039-1051. https://doi.org/10.1093/sysbio/syad031 [↩](#cite-15)
16. <a id="ref-16"></a> Croucher, Nicholas J., Andrew J. Page, Thomas R. Connor, et al. 2015. "Rapid Phylogenetic Analysis of Large Samples of Recombinant Bacterial Whole Genome Sequences Using Gubbins." _Nucleic Acids Research_ 43:e15. https://doi.org/10.1093/nar/gku1196 [↩](#cite-16)
17. <a id="ref-17"></a> Höhler, Dimitri, Julia Haag, Alexey M. Kozlov, Benoit Morel, and Alexandros Stamatakis. 2024. "Performance Assessment of Phylogenetic Inference Tools Using PhyloSmew." _Bioinformatics Advances_ 5:vbaf300. https://doi.org/10.1093/bioadv/vbaf300 [↩](#cite-17)
18. <a id="ref-18"></a> Fourment, Mathieu, Jiansi Gao, Marc A. Suchard, and Frederick A. Matsen IV. 2026. "Assessing the Validity of the Fixed Tree Topology Assumption in Phylodynamic Inference." _Systematic Biology_ syag069. https://doi.org/10.1093/sysbio/syag069 [↩](#cite-18)
19. <a id="ref-19"></a> Nesterenko, Luca, Luc Blassel, Philippe Veber, Bastien Boussau, and Laurent Jacob. 2025. "Phyloformer: Fast, Accurate, and Versatile Phylogenetic Reconstruction with Deep Neural Networks." _Molecular Biology and Evolution_ 42:msaf051. https://doi.org/10.1093/molbev/msaf051 [↩](#cite-19)
20. <a id="ref-20"></a> Hinrichs, Angie, Lily Karim, Yatish Turakhia, Theo Sanderson, and Russ Corbett-Detig. 2026. "Real-Time Accessible Phylogenetics for Every Highly Sampled Virus." _bioRxiv_. https://doi.org/10.64898/2026.09.10.750728 [↩](#cite-20)
