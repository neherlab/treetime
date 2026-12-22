# Per-iteration indel rate re-estimation

The optimizer estimates one rate per alignment before the loop. Recounting events preserves those rates. Normalization of partition rates rescales the indel rates to preserve the products of rates and lengths. See [kb/decisions/optimize-indel-contribution-to-likelihood.md](../decisions/optimize-indel-contribution-to-likelihood.md).

## Proposal

For each included alignment, divide its event count by the sum of current lengths on edges that carry it. Use this estimate at each iteration instead of keeping the initial estimate. The proposal applies only when the indel term is active. With fixed counts, increasing the total length lowers the rate, which changes the next branch-length targets. A conditional rate maximum alone does not establish monotonicity of the whole loop.

> [!IMPORTANT]
> **Investigation required.** Compare the two objectives and check for alternating rates and branch lengths in dense and sparse runs. The reported oscillation near 12,000 events per unit length used an older `sc2/2844` tree with lengths in years and 340 unmatched sequences. It does not establish a cause on the current data.

[kb/issues/M-optimize-indel-rates-not-refitted-after-length-updates.md](../issues/M-optimize-indel-rates-not-refitted-after-length-updates.md)
