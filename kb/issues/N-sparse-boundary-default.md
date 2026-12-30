# Share the downward default across compatible newly missing ranges

After [exact merging](../proposals/sparse-downward-tables.md#stage-1-merge-exact-copies-at-the-boundary), which left SARS-CoV-2 unchanged, distinct vectors can still agree within the configured probability tolerance. In [the census](../reports/2026-12-30-spr-stored-groups.md), only 16 newly missing SARS-CoV-2 tables differed from the local default on occupied rows. They are genuine ranges. Keep their representation even for short intervals.

[Stage 2](../proposals/sparse-downward-tables.md#stage-2-share-the-boundary-default-and-retain-exceptional-ranges) proposes a single missing table with default-valued vectors and separate counts per outgoing message, plus exceptional ranged tables. Use the same builder as exact matching. Preserve explicit rows. Keep specs overlapping explicit candidates on the exact path until their original and final comparisons are both verified. Use the existing fold thresholds.

> [!IMPORTANT]
> **Decision required.** Comparing all rows preserves future lookups. Comparing only occupied rows matches the existing product fold and could allow more sharing. Measure the difference and audit unoccupied lookups under ancestral deletions, changed reference states and SPR before deciding.

Test nonuniform frequencies, mixed rates, zero probabilities and zero-distance exceptional ranges. Compare the original pass and dense likelihoods, fitted candidate gains, selected moves, bytes and timings with the [proposal's checks](../proposals/sparse-downward-tables.md#verification-and-stopping-criteria).
