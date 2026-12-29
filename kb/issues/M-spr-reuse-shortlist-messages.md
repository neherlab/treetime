# Reuse the shortlisted outside messages for fitted scoring

In `packages/treetime/src/partition/marginal/sparse/placement.rs::Placements::fitted_with` each prune gets a cost walk, a starting score walk, a row walk for shortlisted targets and a final fitted score walk. The last two traverse the same paths. `Walk::visit` rebuilds the carried outside messages in both. The fitted arm lengths change only at the final product. This repeated work also occurs for rejected prunes. See the [round measurements](../reports/2026-12-29-spr-rounds.md) and [review](../reports/2026-12-29-spr-review.md#search-cost).

In the row walk retain only what `attachment_log_lh` needs to call the existing product at fitted lengths for each shortlisted target. Keep the outside message, orientation, node and sparse key per partition and use references for the unchanged arms. Release these after this prune. Preserve the absolute normalization terms. A raw fitted row score alone need not include them. Keep the existing third walk as a test oracle.

> [!IMPORTANT]
> **Investigation required.** Measure time saved against extra message retention and copying. The earlier single-walk experiment covered a different tradeoff. Count constructed products, peak memory and search time at identical settings.

Compare every fitted score, ordering and accepted gain on mixed rates, unknown regions, deletions and wide nodes. Include folding on and off, and verify agreement with a fresh pass after applying moves.
