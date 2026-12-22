# Indel contribution to branch length likelihood

## Deviation

v1 includes a Poisson indel term in the per-edge log-likelihood during branch length optimization. v0 has no separate indel event term.

## Rationale

A branch with zero substitutions but one or more indels represents genuine evolutionary change. Without an indel contribution, such branches are assigned zero length, collapsing topology that the indel evidence supports.

The Poisson model adds $\log P(k \mid \mu t)$ to the edge log-likelihood, where $k$ is the observed indel count, $\mu$ is the sum of the indel rates of the alignments carried by the edge ([multi-alignment-partitions.md](multi-alignment-partitions.md)), and $t$ is the branch length. The derivatives $k/t - \mu$ and $-k/t^2$ integrate into the existing Newton optimization.

## Impact

Low for most datasets. Indels are rare in typical viral phylogenetics. The effect is visible on branches where the only signal of divergence is an indel event, and on optimize-loop convergence diagnostics for indel-bearing runs. With the term enabled, it contributes zero throughout a run with no indels.

On alignments of partial genomes the term counts gap runs as deletions and halved the clock rate of built `ebola/362` and `sc2/5100` trees ([kb/issues/M-optimize-indel-term-counts-gap-runs-as-deletions.md](../issues/M-optimize-indel-term-counts-gap-runs-as-deletions.md)); `--no-indels` excludes it.

## Implementation

- `optimize/indel.rs`: Poisson log-likelihood, derivatives, per-alignment rate estimation
- `optimize/dispatch.rs`: indel contribution added to `optimize_edge_lengths`, `guess_initial_branch_lengths`, and the zero-branch optimality check
- `optimize/run_loop.rs`: `run_optimize_loop()` estimates rates at entry. Regraft rounds exclude the term. The final phase uses the same rates for tree-level evaluation and per-edge optimization
- `optimize/likelihood.rs`: `evaluate_with_indels_log_lh_only()`, also used by the timetree branch-length distribution grid (`timetree/inference/branch_length_likelihood.rs`, `timetree/inference/runner.rs`), with `indel_rate` estimated once per pass and `indel_count` computed per edge
- `edge_indel_count()` on the sparse and dense partitions and on `ReconstructionRef`

## Convergence note

For each alignment the indel rate $\hat{\mu} = \sum_e k_e / \sum_e t_e$ is estimated over the edges that carry it once at the start of each `run_optimize_loop()` call [`packages/treetime/src/optimize/run_loop.rs#L48-L53`](../../packages/treetime/src/optimize/run_loop.rs#L48-L53) and rescaled with branch-length units during partition rate normalization. It uses the branch lengths that enter the loop, which come from `guess_initial_branch_lengths` when the input lacks valid lengths. That function bootstraps indel-only edges to `one_mutation` (a small value) when no rate is available, which makes the denominator small and the rate estimate high, biasing those branches shorter. Because the loop does not re-estimate the rate, this bias does not correct itself within one call.

In the final phase `run_optimize_loop()` uses the same per-alignment rates for the recorded outer-loop likelihood and for `optimize_edge_lengths()`. For chains with different segment scopes, see [optimize-series-edges-joint-sum.md](optimize-series-edges-joint-sum.md).

A rate recomputed in every iteration would amplify a 2-cycle caused by the sparse variable/fixed position boundary. On sc2/2844, $\hat{\mu} \approx 12{,}000$ (3751 indels / 0.31 total BL), and a 0.06% BL oscillation shifts $\hat{\mu}$ proportionally across all edges. Computing $\hat{\mu}$ once before the loop avoids this. See [kb/proposals/optimize-convergence-and-robustness.md](../proposals/optimize-convergence-and-robustness.md) P4.

> [!WARNING]
> **Needs review.** The `sc2/2844` figures here come from an earlier version of that dataset: a tree with branch lengths in years and an alignment with 340 sequences without a tip. The dataset now holds 2504 genomes on a tree with branch lengths in substitutions per site (`data/sc2/2844/README.md`). Measure the figures again before relying on them.

`gather_alignment_edge_indel_counts()` in `optimize/gather.rs` counts indels in both dense and sparse reconstructions. For a split alignment it assembles the partition pieces before counting events.

## Alternatives considered

The Poisson count model was chosen over more sophisticated approaches. See the indel models report ([kb/reports/indel-models/1-introduction.md](../reports/indel-models/1-introduction.md)) for a full catalog of indel modeling approaches with scientific background, and [kb/proposals/optimize-indel-model-alternatives.md](../proposals/optimize-indel-model-alternatives.md) for future directions.

Three approaches were evaluated:

1. Affine gap penalty - fixed cost per indel event plus per-position extension cost. Not probabilistic; cannot produce a proper likelihood.
2. TKF91 birth-death process - separates insertion rate $\lambda$ from deletion rate $\mu$ with equilibrium constraint $\lambda < \mu$. Tracks individual indel lengths. Computationally expensive ($O(L^N)$ exact), requires restructuring the per-edge likelihood. Over-parameterized for the branch-length-prevents-zero use case.
3. Poisson indel count (chosen) - one rate per alignment, each indel event has equal weight. Negligible computational cost. Integrates directly into Newton step via additive log-likelihood term.

The primary goal is preventing zero-length assignment on branches with only indel evidence, not reconstructing the indel process. The Poisson model achieves this with minimal implementation and computational cost.

## v0 handling

v0 has no Poisson indel term. When `ignore_gaps` is set and the alphabet includes a gap, `prob_t_profiles()` weights each log-likelihood by the probability of a non-gap state at both ends ([packages/legacy/treetime/treetime/gtr.py#L955-L961](../../packages/legacy/treetime/treetime/gtr.py#L955-L961)).
