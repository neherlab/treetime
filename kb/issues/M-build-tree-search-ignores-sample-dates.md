# The tree search of every tree-building method ignores the sample dates

`treetime build` and `--build-tree` build the topology from the alignment alone, and `timetree` then dates the resulting tree. Holding a topology fixed can bias the quantities that depend on time. <a id="cite-1"></a>[Fourment et al. 2026](https://doi.org/10.1093/sysbio/syag069) [[1](#ref-1)] compared 15 viral datasets with fully Bayesian <a id="gloss-use-1"></a>joint estimation <sup>[1](#gloss-1)</sup> as the reference (numbers from the preprint full text):

- 93% of the clock, root-age, and demographic parameters stayed within ±25% of the joint estimate when the topology came from the Bayesian posterior, against 62% when it came from an IQ-TREE maximum-likelihood tree rooted and dated by TreeTime or LSD
- the mean error of the population sizes of the piecewise-constant model was nearly six times larger with those trees
- for 10 of the 15 datasets, the splits induced by the root placements of the Bayesian samples were absent from the IQ-TREE tree

The substitution and site model parameters were largely robust to the fixed topology. The survey in [kb/reports/feat-tree-infer.md](../reports/feat-tree-infer.md) (section "Time-aware topology inference") found no published maximum-likelihood tree search that uses tip dates, so no method of [kb/proposals/tree-builder-next-methods.md](../proposals/tree-builder-next-methods.md) uses dates in its search. The closest mechanism of TreeTime is the time-aware polytomy resolution of `timetree`, a local change to the topology during dating.

> [!IMPORTANT]
> **Investigation required.** Measure the differences from joint estimates on the datasets of `data/` for the existing builders, with the benchmark below. The Fourment datasets are not those of `data/`, and the dating accuracy table of [kb/decisions/tree-building-methods.md](../decisions/tree-building-methods.md) already shows large differences between builders on some datasets, so the effect on TreeTime's own datasets is open.

## First candidate: Delphy

Delphy <a id="cite-2"></a>[Varilly et al. 2026](https://doi.org/10.1038/s41586-026-11012-6) [[2](#ref-2)] samples timed trees, dates, and model parameters together by Bayesian MCMC on an explicit mutation-annotated tree. It has the MIT license since 17 Dec 2025 [[doc](https://github.com/broadinstitute/delphy/blob/806e4fdc98e044217a001d3bc8c70bbd28538146/README.md?plain=1#L22-L23)], builds as a WebAssembly bundle, and reports 2 to 3 orders of magnitude more effective samples per second than BEAST 2 on a SARS-CoV-2 benchmark and an analysis of 100,000 simulated sequences within a day. Its limits, from the paper:

- **Dates required**: it samples trees for dated sequences, each tip with a minimum and a maximum date. In the H5N1 analysis, sequences without precise dates caused convergence problems, and the authors left them out
- **One substitution model and a strict clock**: HKY with a single partition and a <a id="gloss-use-2"></a>strict molecular clock <sup>[2](#gloss-2)</sup>; the authors plan more flexible models and non-strict clocks
- **Slows on divergent alignments**: it is fast because outbreak datasets have low diversity; for datasets far from parsimonious it stays exact and slows down
- **Authors' benchmarks**: the published comparison with BEAST X, BEAST 2, and IQ-TREE 2 with TreeTime ran on published SARS-CoV-2, Zika, Ebola, and H5N1 datasets and was run by the Delphy authors; the survey of December 2026 found no independent benchmark

## Benchmark plan

- Datasets: the nine datasets of the dating accuracy table. Expect fast runs on `sc2/5100` and `mpox/clade-ii/2000` (low diversity) and slow runs on `lassa/L/500`, `tb/149`, and `dengue/2000` (mean p-distance 0.121, 0.128, and 0.0494)
- Inputs: the alignment and the dates of `metadata.tsv` (`metadata.tsv.xz` for `sc2/5100`)
- Measures: the clock rate and root date error of the table against the dated `tree.nwk`, wall time to a convergence threshold that is fixed before the runs, and peak memory
- Comparison: Delphy against the builders of the dating table and `tree.nwk`, each dated by `timetree`, with the same 30-minute cap, and Delphy's posterior interval against the date intervals of `timetree`
- Check the Delphy MCC tree with a topology distance to each builder's tree to see how far the joint search moves the topology

> [!IMPORTANT]
> **Decision required.** How Delphy, or any dated tree search, enters TreeTime. Every tree-building method returns an undated topology that `timetree` dates again. Delphy returns a dated tree with a posterior, so a method that returns only its topology discards the joint estimate, which is the point of using it. The options:
>
> - **Tree builder method**: `--tree-builder delphy` returns the MCC topology, and `timetree` dates it again. This keeps the one interface of all methods, and it discards Delphy's dates, its posterior, and the joint estimate
> - **Dated input**: Delphy's dated tree enters as input that the analysis commands accept as already dated, and `timetree` skips the dating. This keeps the joint estimate, and it adds an input kind and a rule about which commands re-date
> - **No integration**: the documentation names Delphy as an external tool, and TreeTime reads its tree as any input tree, until an independent benchmark exists. This adds no code, and users who want joint estimation run Delphy themselves
>
> The benchmark above gives the evidence for the choice; no option is chosen.

## Glossary

1. <a id="gloss-1"></a> **Joint estimation.** Bayesian inference that samples the tree topology, the node dates, and the model parameters together, so that the uncertainty of each flows into the others, as in BEAST and Delphy. [↩](#gloss-use-1)
2. <a id="gloss-2"></a> **Strict molecular clock.** The assumption that every branch of the tree evolves at one substitution rate per unit time. [↩](#gloss-use-2)

## References

1. <a id="ref-1"></a> Fourment, Mathieu, Jiansi Gao, Marc A. Suchard, and Frederick A. Matsen IV. 2026. "Assessing the Validity of the Fixed Tree Topology Assumption in Phylodynamic Inference." _Systematic Biology_ syag069. https://doi.org/10.1093/sysbio/syag069 (preprint: https://arxiv.org/abs/2511.22005) [↩](#cite-1)
2. <a id="ref-2"></a> Varilly, Patrick, Mark Schifferli, Katherine Yang, et al. 2026. "Scalable Near-Real-Time Bayesian Phylogenetics for Outbreaks with Delphy." _Nature_ 658:747-756. https://doi.org/10.1038/s41586-026-11012-6 [↩](#cite-2)
