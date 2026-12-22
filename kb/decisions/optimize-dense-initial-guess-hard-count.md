# Dense initial branch length guess uses hard substitution count

v1 computes the dense initial branch length estimate as a hard substitution count divided by effective alignment length. v0 computes a soft Hamming distance using profiles at opposite ends of the branch.

## What v0 does

v0's `optimize_tree_marginal()` ([packages/legacy/treetime/treetime/treeanc.py#L1297-L1346](../../packages/legacy/treetime/treetime/treeanc.py#L1297-L1346)) uses `marginal_branch_profile(node)` for ordinary branches. It returns `pp` (outgroup likelihood at the parent, before propagation to the child) and `pc` (subtree likelihood at the child). The soft Hamming distance is:

```python
hamming_distance = 1 - sum(multiplicity * sum(pp * pc, axis=1)) / sum(multiplicity)
```

The square root of this distance is the middle point of the Brent bracket in `optimal_t_compressed()` ([packages/legacy/treetime/treetime/gtr.py#L871-L887](../../packages/legacy/treetime/treetime/gtr.py#L871-L887)).

## What v1 does

v1's `guess_initial_branch_lengths()` ([packages/treetime/src/optimize/dispatch.rs#L210-L256](../../packages/treetime/src/optimize/dispatch.rs#L210-L256)) computes, from the per-edge sums that `InitialGuessEvidence::gather()` collects ([packages/treetime/src/optimize/gather.rs#L186-L204](../../packages/treetime/src/optimize/gather.rs#L186-L204)):

```
sub_count    = sum of edge_subs().len() across partitions
eff_length   = sum of edge_effective_length() across partitions
sub_estimate = sub_count / eff_length
```

`edge_subs()` on dense partitions ([packages/treetime/src/partition/marginal/dense/partition.rs#L91-L122](../../packages/treetime/src/partition/marginal/dense/partition.rs#L91-L122)) takes the hard `argmax` of parent and child profiles and counts positions where the MAP states differ (excluding non-canonical calls and sites in either endpoint's `non_char` ranges). `edge_effective_length()` ([#L134-L150](../../packages/treetime/src/partition/marginal/dense/partition.rs#L134-L150)) excludes the union of the two endpoint `non_char` ranges.

The guess uses `sub_estimate` when `eff_length` is positive, except that an edge with counted indels and no substitutions uses the indel estimate or one mutation. With zero effective length the guess is one mutation for an edge with counted indels and 0.1 mutations otherwise.

## Why v1 differs

v1 reuses the hard calls from the node profiles instead of computing a dot product of the two branch messages.

The initial guess serves only as a starting point for Newton/Brent optimization. Hard counting is adequate because:

- For the same pair of one-hot profiles, the hard and soft site contributions agree
- For uncertain profiles, the hard count can be higher or lower: it counts 1 for different MAP states and 0 for equal MAP states

## Tradeoffs

**Lost:** fractional distance contributions from uncertain positions.

**Gained:** simpler implementation that reuses `edge_subs()` (shared between sparse and dense partitions). No sensitivity to profile shape at uncertain positions.

## Affected commands

- `optimize` (via `guess_initial_branch_lengths`)
- `timetree` (via `optimize_graph()` for segment trees)
