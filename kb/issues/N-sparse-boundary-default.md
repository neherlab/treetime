# Share the downward default across compatible newly missing ranges

After [exact merging](../proposals/sparse-downward-tables.md#stage-1-merge-exact-copies-at-the-boundary), which left SARS-CoV-2 unchanged, distinct vectors can still agree within the configured probability tolerance. In [the census](../reports/2026-12-30-spr-stored-groups.md), only 16 newly missing SARS-CoV-2 tables differed from the local default on occupied rows. They are genuine ranges. Keep their representation even for short intervals.

[Stage 2](../proposals/sparse-downward-tables.md#stage-2-share-the-boundary-default-and-retain-exceptional-ranges) proposes a single missing table with default-valued vectors and separate counts per outgoing message, plus exceptional ranged tables. Use the same builder as exact matching. Preserve explicit rows. Keep specs overlapping explicit candidates on the exact path until their original and final comparisons are both verified. Use the existing fold thresholds.

Measured on 2026-12-30 after exact merging, with `measure_missing_merge_on_data` on the fitted seed 1 trees:

| Downward table class | SARS-CoV-2 | Mpox |
| --- | ---: | ---: |
| Newly missing, already merged | 250 | 457 |
| Newly missing, within `1e-8` of the default on all four rows | 1,429 | 2,374 |
| The same, containing an explicit site | 25 | 57 |
| Newly missing, within tolerance on occupied rows only | 0 | 0 |
| Newly missing, outside tolerance | 16 | 0 |
| Inherited, all differing from the receiving default | 1,797 | 2,735 |
| Observed | 315 | 485 |

Comparing all rows loses nothing against comparing occupied rows, so the earlier choice between them does not arise. A table costs about 304 bytes besides its intervals. Merging the tables within tolerance would save roughly 0.4 MiB of the 1.35 MiB of downward tables on SARS-CoV-2 and 0.7 MiB of 3.9 MiB on mpox. Inherited tables may shrink as well, which would need an implementation to count. Search time would not change: the search reads only messages into internal nodes.

> [!IMPORTANT]
> **Decision required.** The gain is well under 1 MiB per dataset. Approximate merging changes stored rows by up to `1e-8`. Adopt it only if storage of downward tables becomes a constraint.

Test nonuniform frequencies, mixed rates, zero probabilities and zero-distance exceptional ranges. Compare the original pass and dense likelihoods, fitted candidate gains, selected moves, bytes and timings with the [proposal's checks](../proposals/sparse-downward-tables.md#verification-and-stopping-criteria).
