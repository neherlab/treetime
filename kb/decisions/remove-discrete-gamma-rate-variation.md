# No discrete gamma rate variation: partitions model rate differences between sites

TreeTime v1 has no rate variation across the sites of one partition. Sites that evolve at different speeds go into different partitions, each with its own substitution model and relative rate, for example one partition per codon position (`partitions: codon-positions`, or rules such as `codon_positions: [[1, 2], [3]]`), with `--partition-rates` and share groups (`--shared-params`) ([kb/decisions/multi-alignment-partitions.md](multi-alignment-partitions.md)).

**Type**: Scientific choice for v1, and the removal of a v1 feature. v0 has no rate variation across sites on the command line, so v1 matches v0 here. The v0 Python API has `GTR_site_specific`, which fits one rate per site ([kb/issues/M-gtr-site-specific-model-not-implemented.md](../issues/M-gtr-site-specific-model-not-implemented.md)).

**Status**: Approved on 2026-12-13. It replaces the decision of 2026-11-17 that added `--gamma-categories K`: K rate categories of equal probability per partition, the means of K slices of a gamma distribution with mean 1 and a fitted shape α (Yang 1994).

## Rule

- No command takes `--gamma-categories`, no partition rule takes `gamma_categories`, and `--shared-params` takes `exchange-rates` and `frequencies` only. A config file or partition rule with one of these keys is an error, because the settings deny unknown keys
- The model of a partition is its GTR alone (`struct GTR`, [packages/treetime/src/gtr/gtr.rs#L15](../../packages/treetime/src/gtr/gtr.rs#L15)); the reconstructions hold it directly. Every likelihood, edge contribution, rate step and posterior is that of one scalar rate per partition
- The model document (`--output-model`) has no `gamma` entry. `ancestral --model-file` stops with an error on a document with a `gamma` entry, because the types of the document deny unknown keys ([kb/decisions/model-document-reuse.md](model-document-reuse.md#reader)); read as its GTR alone, whose `mu` is the mean rate of the categories, the partition would give a reconstruction other than that of the run that wrote the document

## Why

- **Sparse mode**: a mixture of K rates ran K full sparse passes, one per category, and needed the log-likelihood of every site from every pass. Sparse messages fold sites without data on a child, and sites whose profile lies within a relative tolerance of a shared profile, into groups ([kb/decisions/sparse-fold-relative-tolerance.md](sparse-fold-relative-tolerance.md)); a site in a group has no log-likelihood of its own. The mixture therefore tracked per-site scales and listed every site where a child has no data, so mixture messages held no partial groups. It also kept one weight per site pattern in the edge contributions, where one pass keeps a few state groups. Sparse mode targets low-diversity data, where the folding gives its speed
- **Cost**: optimize with K = 4 took 25 times as long and 3.0 times the memory on `data/mpox/clade-ii/500` in sparse mode, 12.5 times on `data/mpox/clade-ii/100`, and 7 to 9 times in dense mode on `data/flu/h3n2/500` and `data/zika/86` (measurements of 2026-11-17, release build, `-j 4`)
- **Tree search**: the scores of subtree regrafts in sparse mode come from stored messages of one model ([kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md)); with K category passes, every pass would store and walk its own messages
- **Accuracy**: on JC69 data simulated with continuous gamma site rates (α = 0.5, 10000 sites, 20 replicates, the tree of `data/zika/86`), the error of the total tree length as the log ratio of estimate to truth was -0.0005 ± 0.0096 without rate variation and +0.0012 ± 0.0095 with four categories; on the same tree with branch lengths times 10 it was -0.0144 ± 0.0050 and +0.0306 ± 0.0047. Four categories did not reduce the error of the tree length on either tree
- **Partitions**: the rate differences that matter most in coding sequences are those between codon positions and between genes. Partitions capture them with one scalar rate per partition, run one sparse pass per partition, so its messages keep the partial groups and the folded profiles described above, and let each partition fit its own exchange rates and frequencies, which a gamma mixture on one GTR does not

## Alternatives considered

- **Keep gamma in dense mode only**: dense mode has no folding, but the K passes and the joint estimate of rate and shape remain, and a model that one representation offers and the other refuses splits the settings, the schemas, the model document and the app
- **Partitions from site change counts**: slow, medium and fast partitions from the Fitch changes of each site on the input tree use the same substitutions to choose the partition of a site and to fit its rate, and assign sites without changes, also fast ones that did not change by chance, to the slowest partition. PartitionFinder 2 dropped its k-means split of sites for this reason. On the simulation above, these partitions gave +0.0143 ± 0.0096 and +0.0077 ± 0.0051
- **One rate per site** (v0 `GTR_site_specific`): open in [kb/issues/M-gtr-site-specific-model-not-implemented.md](../issues/M-gtr-site-specific-model-not-implemented.md)

## Verification

The removal deleted the branches that only runs with categories took (the per-site scales, the mixture messages and contributions, the shape step), and the test suite passed. No comparison of outputs before and after the removal is recorded, and no test compared a partitioned run with a former gamma run. `test_model_document_rejects_an_unknown_key` (`packages/treetime/src/gtr/__tests__/test_model_document.rs`) checks that a model document with a `gamma` entry does not read.
