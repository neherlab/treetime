# The dating table lacks results with the branch lengths of each method

A built tree keeps the branch lengths of its method ([kb/decisions/tree-building-methods.md](../decisions/tree-building-methods.md)). The dating accuracy table of that decision was measured with an earlier step that gave every built tree TreeTime's maximum-likelihood branch lengths. The indel setting for the built trees still needs verification. One recorded comparison is the seed-1 `native-parsimony` tree of `sc2/5100`: 6.35e-4 with the branch lengths of the build against 5.89e-4 with the step (reference 9.28e-4; [M-build-native-parsimony-sc2-tree-gives-low-clock-rate.md](M-build-native-parsimony-sc2-tree-gives-low-clock-rate.md)).

The native methods return the number of mutations on a branch divided by the alignment length, without a correction for multiple hits. `timetree` re-estimates the branch lengths in its default mode when no branch is longer than 0.1, but `ancestral` and `homoplasy` use them as they are, so missed multiple hits can shorten branches on divergent data.

> [!IMPORTANT]
> **Investigation required.** Repeat the dating table with the trees as built, and compare `ancestral` on native trees of a divergent dataset (`dengue/2000`, `lassa/L/500`) with and without `treetime optimize --build-tree --no-merge-shared-mutations --no-hoist-reversions --no-indels` branch lengths.
