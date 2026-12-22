# Pruning (v1-Only Command)

- [x] **Prune command** (no v0 standalone equivalent)
- [x] Tree input from `--tree`
- [x] Optional alignment input from `--alignment`, one or several files
- [x] Tips without a sequence in a file are filled as unknown; the run stops when a file misses more than a third of the tips
- [x] Output pruned Newick and Nexus trees by default; Auspice JSON, UShER MAT, graph JSON and Graphviz DOT on request

## Pruning Criteria

- [x] Short branch pruning (`--collapse-short` threshold)
- [/] Empty branch pruning (`--collapse-empty`, requires alignment): the check counts substitutions across files but ignores indels ([kb/issues/M-prune-collapse-empty-ignores-indels.md](../issues/M-prune-collapse-empty-ignores-indels.md))
- [x] Name-based pruning (`--remove`, `--remove-file`)
- [x] Merge of polytomy siblings that share substitutions, after the pruning (`--merge-shared-mutations`, requires alignment); the merge rule is in [optimize.md](optimize.md#topology-cleanup-v1-only)

## Validation

- [x] `--collapse-empty` or `--merge-shared-mutations` without `--alignment` returns explicit error
- [x] A given alignment loads sparse partitions and compresses sequences; the tree outputs carry its mutations
- [x] `--gap-fill` replaces terminal gaps with the ambiguous character by default, as in the other sequence commands
- [x] Mutation counts come from sparse edge substitutions

## Pruning Workflow

- [x] Two-pass strategy
  - [x] Internal-edge collapse pass
  - [x] Graph rebuild
  - [x] Leaf-removal pass
  - [x] Graph rebuild
- [x] Internal edge collapsed when: shorter than threshold, empty of substitutions, or target node name selected; the edges are chosen before any collapse changes them ([kb/issues/M-prune-internal-edges-chosen-before-any-collapse.md](../issues/M-prune-internal-edges-chosen-before-any-collapse.md))
- [x] Leaf pass removes only selected leaf names
- [x] Recursive collapse of parents left with at most one child, the root excepted
- [x] Edge collapse with data merging (branch length sum, mutation union)
