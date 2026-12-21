# Some IQ-TREE fast trees of sc2/5100 give a clock rate far below the reference

IQ-TREE with the `fast` preset (`-m GTR -ninit 2 -n 2 --epsilon 0.05`) returns, for some seeds, a tree of `data/sc2/5100` that `timetree` dates with a clock rate of 2.6e-4 to 3.0e-4 and a root in 2011 to 2015, while the reference tree gives 9.28e-4 and 2019.59 and the other seeds give 8.1e-4 to 9.0e-4. The low trees occur in process and in the standalone binary of the same version, each for one of three seeds, so they come from the search, not from the library call or a TreeTime step.

| IQ-TREE 3.1.4 `fast`, 8 threads | Seed 1            | Seed 2            | Seed 3            |
| ------------------------------- | ----------------- | ----------------- | ----------------- |
| In process, as returned         | 3.00e-4 / 2014.72 | 8.06e-4 / 2019.12 | 8.95e-4 / 2019.27 |
| In process, after the step      | 2.70e-4 / 2012.00 | 7.54e-4 / 2019.04 | 4.16e-4 / 2018.56 |
| Standalone binary               | 8.35e-4 / 2019.52 | 2.56e-4 / 2011.82 | 8.20e-4 / 2019.44 |

Each cell: clock rate / root date from `treetime timetree --config data/sc2/5100/timetree.yaml --tree <tree> -j 8`, from a development release binary that still had the branch-length step. "As returned" is the Newick string of the library with the original names restored, captured before `nwk_read`; "after the step" is the output of `treetime build` of that binary, which re-fitted the branch lengths of every built tree by TreeTime's maximum likelihood with the indel term; a built tree now keeps the branch lengths of the library. Three in-process seed-1 builds all gave the low rate (2.68e-4 to 2.70e-4 after the step), with trees 146 to 155 splits apart from one another. The step lowers seed 3 through its indel term ([M-optimize-indel-term-counts-gap-runs-as-deletions.md](M-optimize-indel-term-counts-gap-runs-as-deletions.md)); without the term it gives 8.49e-4.

The log-likelihood does not mark the low trees: under IQ-TREE `-m GTR+F -te`, the in-process seed-1 tree scores -302389.5, the standalone seed-1 tree at 8 threads -302273.4, and the in-process seed-42 tree, which dates to 7.56e-4, -302059.3. The dating of sc2 depends on details of the topology that the likelihood hardly sees.

The table of dating accuracy in [kb/decisions/tree-building-methods.md](../decisions/tree-building-methods.md) uses `iqtree` `fast` as its reference column. With one seed, that cell on sc2 can have a clock-rate error of 0.7, so the table gives the median of three seeds there.

> [!IMPORTANT]
> **Investigation required.** Find which part of the low trees moves the root-to-tip slope (the placement of the early lineages or of the 2025 and 2026 clades, as in [M-build-native-parsimony-sc2-tree-gives-low-clock-rate.md](M-build-native-parsimony-sc2-tree-gives-low-clock-rate.md)), and whether the `thorough` preset avoids them. Until then, a calibration on sc2 needs several seeds per method.
