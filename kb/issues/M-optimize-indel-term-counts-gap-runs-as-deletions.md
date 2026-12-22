# The indel term of branch-length optimization counts gap runs of partial genomes as deletions

`treetime optimize` and `timetree` add a Poisson indel term to the log-likelihood of each branch ([kb/decisions/optimize-indel-contribution-to-likelihood.md](../decisions/optimize-indel-contribution-to-likelihood.md)). The term counts the gap runs that the reconstruction places on a branch as indel events. In the measurements below, where gap runs can represent missing sequence rather than deletions, the term lengthened the tip branches of incomplete genomes and lowered the clock rate that `timetree` estimates from the tree. `optimize` and `timetree` include the term by default in branch-length optimization. Regraft rounds exclude the term. `--no-indels` excludes it from the final phase as well.

| Tree of `ebola/362`                                           | Clock rate | Root date |
| ------------------------------------------------------------- | ---------- | --------- |
| Reference `tree.nwk`                                          | 7.79e-4    | 2013.93   |
| FastTree in process, as the library returned it               | 7.74e-4    | 2013.93   |
| The same tree, `treetime optimize` with the indel term        | 4.47e-4    | 2013.00   |
| The same tree, `treetime optimize --no-indels`                | 7.74e-4    | 2013.94   |
| The same tree, v0 `TreeAnc.optimize_tree_marginal`            | 7.53e-4    | 2013.92   |
| Reference `tree.nwk`, `treetime optimize` with the indel term | 4.48e-4    | 2013.03   |
| Reference `tree.nwk`, v0 `TreeAnc.optimize_tree_marginal`     | 7.53e-4    | 2013.92   |

Settings: a development release binary, 8 threads; `treetime optimize --no-merge-shared-mutations --no-hoist-reversions`; each tree dated by `treetime timetree --config data/ebola/362/timetree.yaml --tree <tree> -j 8`. The v0 rows use `TreeAnc(gtr="JC69").optimize_tree_marginal(max_iter=10, infer_gtr=True, damping=0.0, LHtol=0.1)`, the defaults of v1 `treetime optimize`.

On the FastTree tree, the term changes no split. It lengthens 46 branches from below 1e-7 to above 1e-5, and the tips with many gap characters most: `0106_C2_PL7375` (555 gap characters in 19006 columns) from 1.1e-4 to 8.5e-4, `1507_C1_18636_EMLH` (128) from 5.3e-5 to 3.1e-4. The root-to-tip correlation of `timetree` falls from 0.89 to 0.59. Without the term, no branch that both trees share moves by more than 2.5e-5. The term changes `flu/h3n2/500` by less than 0.1% and the `sc2/5100` reference tree by 0.4%, but halves the clock rate of one `sc2/5100` IQ-TREE tree (seed 3: 8.49e-4 without the term, 4.16e-4 with it), so its effect depends on where a topology places the gapped sequences.

On `mpox/clade-ii/2000` the term also changes the topology that the sequences support (measured 2026-12-15): from one native parsimony tree with 622 internal nodes, `treetime optimize` ends with 972 internal nodes and an IQ-TREE log-likelihood under a fixed GTR+F model 225 below that of `--no-indels` (621 nodes), and with `--regraft-radius 2 --regraft-slack 1` with 1,024 nodes and 440 below (624 nodes), where the regraft rounds without the term gain 153. treetime's own sequence log-likelihood of the same tree is about 1,860 lower when the run includes the term. On ebola/362, rsv/a/1000 and sc2/5100 the term costs 2 to 26 log units.

> [!IMPORTANT]
> **Decision required.** How `optimize` and `timetree` should treat gap runs. Options:
>
> - Count only gap runs of complete genomes as indels, and treat the gaps of incomplete genomes as missing data, which needs a rule that tells the two apart (for example, gap runs that several tips share, or a minimum fraction of called sites)
> - Turn the term off by default, as v0 has no separate Poisson indel term, and add a flag that switches it on for alignments of complete genomes
