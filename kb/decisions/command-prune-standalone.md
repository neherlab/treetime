# Standalone tree pruning command

v1 exposes tree pruning as a standalone CLI command `treetime prune` with three independent pruning criteria: short branches, empty branches (zero mutations), and explicit node names. v0 has only an internal `prune_short_branches()` method with a hardcoded probabilistic threshold, not accessible from the CLI.

## What v0 does

v0 prunes short branches inside `TreeAnc.prune_short_branches()` ([packages/legacy/treetime/treetime/treeanc.py#L1475-L1495](../../packages/legacy/treetime/treetime/treeanc.py#L1475-L1495)), called by `TreeAnc.optimize_tree()` when `prune_short=True` (the default). The method operates on internal nodes only and applies two criteria together:

1. Branch length below `0.1 * one_mutation`, where `one_mutation = 1.0 / sequence_length` (relative threshold scaled by alignment size).
2. Probability of identical parent-child sequences exceeds 0.1, computed via `gtr.prob_t()` at time zero (GTR transition probability at zero divergence).

Both conditions must hold for pruning to occur. The threshold is not user-configurable.

v0 does not support pruning by mutation count or by explicit node name. There is a `--prune-outliers` flag in the `clock` argument parser, but that removes temporal outliers (sequences whose dates are inconsistent with the molecular clock), not topologically short or empty branches.

## What v1 does

v1 adds a dedicated `treetime prune` subcommand ([packages/app-commands/src/commands/prune/run.rs#L29-L131](../../packages/app-commands/src/commands/prune/run.rs#L29-L131)) that operates on an input tree (and optionally an alignment) and writes a pruned tree.

### CLI arguments

| Argument              | Default    | Purpose                                                     |
| --------------------- | ---------- | ----------------------------------------------------------- |
| `--tree`              | (required) | Input tree in Newick or Nexus                           |
| `--alignment`         | (none)     | FASTA alignment (required if `--collapse-empty`)            |
| `--alphabet`          | `nuc`      | Nucleotide or amino acid alphabet                           |
| `--output-all` (`-O`) | (optional) | Output directory for default outputs                        |
| `--collapse-short`    | (none)     | Threshold for short branch pruning (substitutions per site) |
| `--collapse-empty`    | false      | Prune branches with zero mapped mutations                   |
| `--remove`            | (none)     | Comma- or space-separated node names to remove                        |
| `--remove-file`       | (none)     | File with node names to remove (one per line)               |

### Algorithm

The command runs two passes over the tree:

Pass 1: Internal node pruning ([packages/treetime/src/prune/prune.rs#L38-L79](../../packages/treetime/src/prune/prune.rs#L38-L79)). For each edge targeting an internal node, any of three independent criteria triggers pruning:

- Short branch: branch length < user-specified threshold (strict less-than).
- Empty branch: mutation data is present for the edge AND total mutation count is zero across all partitions. Edges with no partition data (`None`) are preserved: unknown is not the same as zero.
- Named node: target node's name appears in the user-provided set.

When an internal node is pruned, its children are reconnected to its parent via `Graph.collapse_edge()` ([packages/treetime-graph/src/graph_ops.rs#L136-L183](../../packages/treetime-graph/src/graph_ops.rs#L136-L183)). Branch lengths are summed when both edges have values. The command selects edges before any collapse and composes substitutions and indels along each reconnected path (`chain_into_child()` in `packages/treetime/src/partition/marginal/sparse/alignment_indels.rs`).

Pass 2: Leaf pruning ([packages/treetime/src/prune/prune.rs#L98-L155](../../packages/treetime/src/prune/prune.rs#L98-L155)). Only the named-node criterion applies to leaves. Short-branch and empty-branch pruning do not affect leaves. When a leaf is removed, the algorithm recursively collapses parent nodes that become childless or unary (have at most one child and are not root).

With `--alignment`, `--merge-shared-mutations` can group sibling branches with shared substitutions after pruning.

Output: `prune.nwk` and `prune.nexus` in the output directory.

## Scientific background

### Short branches in phylogenetic trees

Branch lengths in phylogenetic trees represent evolutionary distance in substitutions per site. Very short branches indicate negligible observed divergence between ancestor and descendant. These arise from:

- Insufficient phylogenetic signal. When an alignment is short relative to the divergence time, many true branching events produce zero or near-zero observed substitutions. The branching order among these nodes is effectively unresolved.
- Rapid radiation. When lineages diverge in quick succession (adaptive radiation, founder events, epidemic expansion), the intervening internal branches are genuinely short, and the tree topology at these nodes is a soft polytomy.
- Overresolved input trees. Parsimony and distance methods can produce fully resolved binary trees even when data support only partial resolution. The spurious internal branches have near-zero lengths.

Collapsing short branches converts the resolved but unsupported binary splits into multifurcations (polytomies) that honestly represent the phylogenetic uncertainty. This is standard practice before downstream analysis: bootstrap support thresholds, Bayesian posterior probability cutoffs, and branch length thresholds all serve the same purpose of removing resolution that the data cannot support.

### Zero-mutation branches

> [!WARNING]
> **Needs review.** `--collapse-empty` describes branches without any state transition (`packages/app-commands/src/commands/prune/args.rs#L241-L247`), but `get_edge_num_muts()` counts only Fitch substitutions (`packages/treetime/src/prune/prune.rs#L81-L96`). An edge with only indels can therefore collapse. See [kb/issues/M-prune-collapse-empty-ignores-indels.md](../issues/M-prune-collapse-empty-ignores-indels.md).

Zero mapped substitutions on one branch do not imply identical sequences throughout the subtree. These branches arise when:

- Multiple identical sequences exist in the alignment (common in closely related viral isolates during an outbreak).
- The internal branching order among identical sequences was resolved arbitrarily by the tree-building algorithm.

Pruning zero-mutation branches collapses these arbitrary resolutions. When the sequences are identical, their branching order cannot be inferred from the alignment.

### Taxon pruning and tree surgery

Removing specific taxa (leaves) from a phylogenetic tree is a standard preprocessing step in phylogenetics. Common use cases include removing outlier sequences (contaminated, misidentified, or low-quality), focusing analysis on a geographic or temporal subset, and pruning duplicate or redundant sequences. After leaf removal, the resulting degree-2 internal nodes (a parent with a single child) are collapsed by summing the two branch lengths, preserving the total evolutionary distance.

## Differences from v0's internal pruning

| Aspect                  | v0 (`prune_short_branches`)                           | v1 (`prune` command)                                             |
| ----------------------- | ----------------------------------------------------- | ---------------------------------------------------------------- |
| Exposure                | Internal method, called automatically                 | Standalone CLI subcommand                                        |
| Short branch threshold  | Hardcoded: `0.1 / sequence_length`                    | User-specified via `--collapse-short`                            |
| Probabilistic criterion | Requires P(identical sequences) > 0.1 via GTR         | No probability check                                             |
| Empty branch criterion  | Not available                                         | `--collapse-empty` with Fitch mutation counts                    |
| Named node removal      | Not available                                         | `--remove`, `--remove-file`                                      |
| Leaf pruning            | Not available                                         | By explicit name                                                 |
| Branch length handling  | Children reparented without branch length summation   | Branch lengths summed when both edges have values                |
| Mutation handling       | No mutation tracking                                  | Substitutions and indels composed along the path                       |
| Recursive cleanup       | Not needed (only internal, never creates unary nodes) | Recursive collapse of childless/unary parents after leaf removal |

## Practical impact

Users can run `treetime prune --tree=tree.nwk --alignment=aln.fasta --collapse-short=1e-6 --collapse-empty --output-all=out/` to simplify a tree before downstream analysis. The command is composable with other v1 commands: prune first, then run ancestral reconstruction or timetree inference on the simplified tree.

The three pruning criteria are independent and can be combined freely. Using `--collapse-empty` without `--alignment` produces an error. Using `--collapse-short` or `--remove` without `--alignment` works on topology and branch lengths alone.
