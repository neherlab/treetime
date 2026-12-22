# Edges in series are optimized as one sum

On a tree with a reversible model the likelihood depends only on the sum of edges joined by a node without data of its own and with exactly two incident edges: a bifurcating root or a single-child internal node (Felsenstein's pulley principle). v1 optimizes the sum of each such chain once per iteration and keeps the ratios of the chain's edge lengths. v0 does this for the bifurcating root only.

**Type**: Behavioral change (same estimand at the root; extended to single-child nodes).

**v0 location**: `optimize_tree_marginal()` at [`packages/legacy/treetime/treetime/treeanc.py#L1317-L1337`](../../packages/legacy/treetime/treetime/treeanc.py#L1317-L1337). Optimizes the root arc from the profiles of both subtrees, damps the total, distributes it by the previous ratio. The block runs once per root child, so the root arc is optimized and damped twice per iteration.

**v1 location**: `optimize_edge_lengths()` and `struct SeriesChain` in [`packages/treetime/src/optimize/dispatch.rs`](../../packages/treetime/src/optimize/dispatch.rs).

## Algorithm

1. Chains are the connected groups of edges joined through non-leaf nodes with exactly two incident edges. Leaves are the only nodes with data. A single-child root has only one incident edge, so it does not join two edges into a chain.
2. Before the per-edge pass, each chain records its length ratios (equal split if the sum is zero) and picks its longest edge.
3. The longest edge is optimized with the other chain edges held at their current lengths. The Poisson indel term uses the indel count of the whole chain and is evaluated at the sum: the optimized length plus the held lengths (`struct IndelTerm` in [`packages/treetime/src/optimize/indel.rs`](../../packages/treetime/src/optimize/indel.rs)). The result plus the held lengths estimates the optimal sum subject to the held lengths as a lower bound. The held edges are skipped in the per-edge pass.
4. The sum is distributed by the recorded ratios. Per-edge damping preserves the ratios.
5. If the optimized edge's optimum is zero, the optimal sum is at most the held lengths. Without indels on the chain, the chain is set to zero, and the next iteration optimizes the sum exactly from zero. With indels, a zero sum has likelihood zero, so the sum is set to the held lengths and the next iterations shrink it further.

The indel term is exact for a common rate across the chain. On a segment graph the chain uses its first edge's rate even when the edges carry different segments ([kb/issues/M-optimize-segment-graphs-topology-fixed.md](../issues/M-optimize-segment-graphs-topology-fixed.md)). Indel counts $k_i$ belong to the individual edges, and the likelihood of the outer loop adds one Poisson term per edge. With the ratios $r_i$ fixed and $K = \sum_i k_i$,

$$
\sum_i \log \mathrm{Pois}(k_i \mid \mu r_i s) = \log \mathrm{Pois}(K \mid \mu s) + \log \mathrm{Mult}(k \mid K, r)
$$

The multinomial term does not depend on the sum $s$, so the Poisson term of the whole chain at the sum has the same maximum as the per-edge terms of the loop.

## Rationale

Optimizing the two edges of a two-edge chain independently against the same messages gives $s_{n+1} = 2s^* - s_n$ for the sum: a neutral 2-cycle around the optimum $s^*$. With damping weight $d$ the error factor is $2d - 1$, so the loop converged only through heavy damping. With the joint sum, $s^*$ is reached in one undamped iteration for fixed messages when the optimal sum exceeds the held length and the solver finds the maximum.

## Evidence

Simulated data from `validation/` (fixed topology, perturbed start), damping 0, root sum relative to its converged value over iterations 1-4: independent updates 2-cycle (const rep00 L1000 mu0.01: 0.89, 1.12, 0.89, 1.11; exp rep07 L1000 mu0.01: 1.58, 0.65, 1.36, 0.65) and stop by the `Worsened` rule up to 5 log-lh below the best; joint sums are within 1.3% after one iteration and exact after one to three on all six sets tested. `test_root_preservation.rs` checks ratio preservation, the zero-start split, the zero optimum with and without indels, and that one step with fixed messages reaches the optimum of the single edge that replaces the chain after rerooting, for the root and for a chain through a single-child node, with and without indels.
