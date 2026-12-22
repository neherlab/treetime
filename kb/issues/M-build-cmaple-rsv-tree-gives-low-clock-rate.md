# The CMAPLE tree of rsv/a/1000 gives a clock rate seven times below the reference tree

`timetree --build-tree --tree-builder cmaple` on `data/rsv/a/1000` (967 samples) dates the CMAPLE tree with a clock rate of 1.09e-4 substitutions per site per year. `timetree` on the dataset's `tree.nwk` with the same alignment and metadata gives 7.53e-4.

| Tree                 | Clock rate | Run time |
| -------------------- | ---------- | -------- |
| `cmaple`, built      | 1.09e-4    | 78 s     |
| Reference `tree.nwk` | 7.53e-4    | -        |

Both runs used a release build with 8 threads on the build host. On the other datasets of the same timing runs, the CMAPLE tree stays within 10% of the reference rate: `ebola/362` 8.03e-4 against 7.79e-4, `flu/h3n2/500` 3.15e-3 against 3.47e-3, `sc2/2844` 9.19e-4 against 9.06e-4.

> [!IMPORTANT]
> **Investigation required.** The cause is not traced, and the seed of the run is not recorded. Collect: the root date and the clock-filter outliers of both runs, the result of other seeds and of the other builders (`iqtree`, `fasttree`, `native-parsimony`, and once measured, `raxml-ng`, `raxml8`, and `veryfasttree` per [N-build-new-methods-dating-accuracy-unmeasured.md](N-build-new-methods-dating-accuracy-unmeasured.md)) on `rsv/a/1000`, and the rate of `timetree --tree` on the CMAPLE tree written with `--output-all`, to tell a wrong topology or root from a dating difference on the same tree. Also check whether CMAPLE 2.0.0 site-rate variation (`MATRIX`, which raises the `data/rsv/a/2000` fixed-topology log-likelihood by 955 units; [N-build-cmaple-site-rates-and-polytomies-deferred.md](N-build-cmaple-site-rates-and-polytomies-deferred.md)) resolves the rate difference.

## Fix direction

Depends on the cause. If CMAPLE returns a tree whose root-to-tip distances carry no temporal signal, record it in `kb/decisions/tree-building-methods.md` with the datasets where `cmaple` is not a good default.
