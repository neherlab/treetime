# Measure the locality and accuracy of a sparse SPR walk

After [placement scoring](M-optimize-spr-placement-score.md), implement the [read-only walk](../proposals/likelihood-spr-refinement.md#the-pruned-walk). Compare fresh products with factor replacement on identical cuts, including large polytomies and near-zero entries. Track the sites where removing a contribution changes coverage. Reconstruct outside evidence on demand. Require the fitted tree and its messages to remain unchanged on rejection and cancellation.

Benchmark against exhaustive search within the same radius. Separate losses from candidate filtering, length initialization and propagation stops. Report work and peak temporary storage by shape, size, missingness and radius, including long tails. Recommend limits only after comparing gain against cost.

## Read-only reference walk

The [test-only implementation](../../packages/treetime/src/partition/marginal/sparse/placement/walk.rs) starts from a fitted ordinary tree. For a non-root binary fork it virtually replaces the two surviving edges with one transition over their summed raw lengths. The original split and pendant lengths define the stay at distance zero. The two directions through the former fork reuse its Fitch reference to translate the messages. This avoids constructing a replacement node or rewriting either edge.

Each further step scores the edge before propagating across it. Towards the root, the descendant product changes. Away from the root, the outside product changes. Fresh products exclude the destination and use the incoming changed message in place of its cached counterpart. Only a root product introduces the prior. Trial scores are relative to the same forest. For this comparison all other target edges split at the midpoint with the old pendant length.

The traversal holds one incoming sparse message and a neighbor cursor per active path vertex, a reversible map of net substitutions and one reusable vector of changes. Trials stream to the caller. The radius counts edge steps from the stay. No fitted messages are mutable. Rejecting or cancelling a walk discards the stack. The optional reference replay scans sequences for verification only.

The comparison method caches one additional reciprocal of the old incoming factor per active branching vertex. For each outgoing direction it multiplies the old outgoing message, this reciprocal and the changed incoming message using their individual Fitch references. A nonfinite divisor or one at or below machine epsilon selects fresh products for the frame. This threshold is experimental. Replacing a factor cannot undo information lost earlier through folding or numerical underflow.

This first walk requires full coverage at the fork, the detached root, visited endpoints and the children used in fresh products. It stops with an error on unsupported inputs. In particular, the fitted ancestor posteriors used by the standalone scorer would be stale after a coverage-changing prune. A pruned view of those posteriors is still needed. Measure row costs and memory before choosing a strategy for large stars.

On the binary-cut fixture both methods matched the rebuilt forest budgets within `1e-9` for the stay and all eight alternative edges. Tests cover radii zero through three, backtracking through the root, and reuse of the fit after cancellation. On a separate 32-sibling fixture, the outgoing products consumed 1,024 factors with fresh products and 96 with replacement, with agreement within `1e-9`. These counts exclude reference changes, propagation and reciprocal construction. They do not establish a runtime speedup.

Each trial identifies the stay, a fresh product, a successful replacement or a fallback to fresh products. The 96-factor comparison is the best case with no fallback. Rescaling one old input row by `1e-30` exercises the reciprocal guard without changing the row's likelihood ratios. All 32 outgoing trials then fall back together. This synthetic check measures the effect of the guard, not the incidence of tiny entries in fitted trees.

## Not yet measured

- Compare both methods with folding enabled and disabled throughout fitting and traversal. Find cases where replacement changes a score or the winning edge, and check both against full rebuilds.
- Measure fallback frequency by frame and by trial on real alignments, including naturally small probabilities. Record how often one row prevents replacement for a large set of siblings.
- Measure row visits, runtime and peak scratch memory across degrees and radii, including propagation, reference changes and reciprocals. Separate filtering and early propagation stops from the exhaustive walk.
