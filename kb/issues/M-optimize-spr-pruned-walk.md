# Measure the locality and accuracy of a sparse SPR walk

After [placement scoring](M-optimize-spr-placement-score.md), implement the [read-only walk](../proposals/likelihood-spr-refinement.md#the-pruned-walk). Compare fresh products with factor replacement on identical cuts, including large polytomies and near-zero entries. Track the sites where removing a contribution changes coverage. Reconstruct outside evidence on demand. Require the fitted tree and its messages to remain unchanged on rejection and cancellation.

Benchmark against exhaustive search within the same radius. Separate losses from candidate filtering, length initialization and propagation stops. Report work and peak temporary storage by shape, size, missingness and radius, including long tails. Recommend limits only after comparing gain against cost.
