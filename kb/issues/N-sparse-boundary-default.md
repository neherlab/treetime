# Share the downward default across compatible newly missing ranges

After [exact merging](../proposals/sparse-downward-tables.md#stage-1-merge-exact-copies-at-the-boundary), which left SARS-CoV-2 unchanged, distinct vectors can still agree within the configured probability tolerance. In [the census](../reports/2026-12-30-spr-stored-groups.md), only 16 newly missing SARS-CoV-2 tables differed from the local default on occupied rows. They are genuine ranges. Keep their representation even for short intervals.

[Stage 2](../proposals/sparse-downward-tables.md#stage-2-share-the-boundary-default-and-retain-exceptional-ranges) proposes a single missing table with default-valued vectors and separate counts per outgoing message, plus exceptional ranged tables. Use the same builder as exact matching. Preserve explicit rows. Keep specs overlapping explicit candidates on the exact path until their original and final comparisons are both verified. Use the existing fold thresholds.

Measured on 2026-12-30 after exact merging, with `measure_missing_merge_on_data` on the fitted seed 1 trees and terminal gaps filled as on the command line:

| Downward table class | SARS-CoV-2 | Mpox |
| --- | ---: | ---: |
| Newly missing, already merged | 253 | 459 |
| Newly missing, within `1e-8` of the default on all four rows | 3,814 | 3,663 |
| The same, containing an explicit site | 107 | 78 |
| Newly missing, within tolerance on occupied rows only | 0 | 0 |
| Newly missing, outside tolerance | 258 | 935 |
| Inherited, all differing from the receiving default | 4,913 | 4,581 |
| Observed | 793 | 1,799 |

Comparing all rows loses nothing against comparing occupied rows, so the earlier choice between them does not arise. A table costs about 304 bytes besides its intervals. Merging the tables within tolerance would save roughly 1.1 MiB of the 3.4 MiB of downward tables on SARS-CoV-2 and 1.1 MiB of 5.8 MiB on mpox. Inherited tables may shrink as well, which would need an implementation to count.

The [locality report](../reports/2026-12-30-sparse-message-locality.md#where-the-downward-tables-are) adds a search rationale. These tables are read in SPR walk products and are the sources of inherited ranges. Counts can come from `PathStates` on demand.

> [!IMPORTANT]
> **Decision required.** The storage gain is about 1 MiB per dataset. Approximate merging changes stored rows by up to `1e-8`. Decide together with [stage 3](../proposals/sparse-downward-tables.md#stage-3-evaluate-deferred-propagation-of-inherited-ranges), for which these rows are the boundary sources.

Test nonuniform frequencies, mixed rates, zero probabilities and zero-distance exceptional ranges. Compare the original pass and dense likelihoods, fitted candidate gains, selected moves, bytes and timings with the [proposal's checks](../proposals/sparse-downward-tables.md#verification-and-stopping-criteria).
