# Dating accuracy of `raxml8`, `raxml-ng`, and `veryfasttree` is not measured

The dating accuracy table of [kb/decisions/tree-building-methods.md](../decisions/tree-building-methods.md) has one column for each of `native-parsimony`, `native-nj`, `cmaple`, `iqtree`, and `fasttree`. The three methods chosen in [kb/proposals/tree-builder-next-methods.md](../proposals/tree-builder-next-methods.md) have no column, so nothing says how well `timetree` dates a tree from them. The baselines below are probes on upstream program builds that score trees, not dates, on three datasets.

> [!IMPORTANT]
> **Investigation required.** TreeTime supports all three methods when their libraries are available (`BuildMethod::RaxmlNg`, `BuildMethod::Raxml8`, and `BuildMethod::Veryfasttree` in [`packages/treetime/src/build/method.rs`](../../packages/treetime/src/build/method.rs)). Run the procedure below, add one column per method to the table of the decision file, and state the thread and target results next to it.

## Procedure

The protocol of the real-data table in [N-build-method-accuracy-table-rests-on-one-seed.md](N-build-method-accuracy-table-rests-on-one-seed.md) applies, with these values:

- Datasets: all nine of the table: `mpox/clade-ii/2000`, `ebola/362`, `sc2/5100`, `zika/86`, `rsv/a/2000`, `flu/h3n2/500`, `dengue/2000`, `lassa/L/500`, `tb/149`
- Build: `treetime build --tree-builder <method> --seed 1 -j 8` with the default preset, capped at 30 minutes
- Branch lengths: `treetime optimize --no-merge-shared-mutations --no-hoist-reversions --no-indels` on each built tree and the reference `tree.nwk`, with the indel setting of the existing columns to be verified as in the real-data protocol
- Dating: `treetime timetree --config data/<dataset>/timetree.yaml --tree <tree>`
- Measures: absolute relative clock-rate error and absolute root-date error against the dated `tree.nwk` of the dataset; a build or dating that fails or exceeds the cap is recorded as such

Two comparisons come on top of the table, each on the datasets that finish within the cap:

- **Across thread counts**: build with 1, 4, and 8 threads and compare the trees (identical Newick text; for trees that differ, the log-likelihood of each under one fixed-topology scoring and the dating errors). `veryfasttree` with `threads_mode: fast`, and any method with several threads, can differ
- **Across targets**: build the same input on x86_64, aarch64, and in WebAssembly with the same seed and thread count, and compare the trees the same way

## Baselines from the probes

The probes ran on upstream program builds, one seed per cell, and scored topologies with IQ-TREE 3.1.4 `-m GTR+G4 -te`. They show what the procedure should find:

- **RAxML-NG 2.0.4** (`GTR+G`, seed 1): the trees of `zika/86` are byte-identical with 1, 4, and 8 threads, and those of `flu/h3n2/500` with 4 and 8 threads. `flu/h3n2/500` takes 119 to 267 s, so it fits the cap. On `rsv/a/2000`, `--tree pars{1}` ran longer than 34 minutes, with model optimization at 11 minutes and the first SPR round unfinished, so expect an "over 30 min" cell
- **RAxML 8** (`-f d -m GTRCAT -c 25 -p 235813`): on `flu/h3n2/500` with the SSE3 kernel, 1 thread takes 63 s and 4 threads 22 s, and the 4-thread tree scores -12752.76, the same as the 1-thread tree. On `rsv/a/2000` 8 threads take 3,577 s and 1 thread more than 6,540 s, so expect an "over 30 min" cell. The AVX2 kernel returns another tree on `flu/h3n2/500` (-12752.77), so the CPU kernel belongs to the comparison ([N-build-library-archives-built-without-avx2.md](N-build-library-archives-built-without-avx2.md))
- **VeryFastTree 4.0.5** (`-double-precision -nt -nosupport -seed 1`): the thread count changes the tree of `flu/h3n2/500` (1 thread -12762.20, 4 and 8 threads -12760.50) and of `rsv/a/2000` (1 thread -335990.08 in 225 s, 4 threads -335564.90 in 136 s, 8 threads -335548.59 in 119 s). FastTree 2.2.0 scores -12759.24 and -335479.52 with 1 thread on the same datasets
