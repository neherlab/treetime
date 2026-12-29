# Reduce repeated full searches late in an SPR cycle

At `3e03a8b68`, `packages/treetime/src/partition/marginal/sparse/rounds.rs::candidates` scans every edge on every round. In the [500-tip run](../reports/2026-12-29-spr-review.md#search-cost), two empty rounds cost 32.4 s of 88.0 s of search. A round that found just one candidate cost another 9.3 s. The [earlier measurements](../reports/2026-12-29-spr-rounds.md) show this also on two smaller datasets.

Try searching prunes around the last accepted footprints first within a cycle. Refresh candidate scores on the current messages. Require a full scan before declaring convergence, reset after any global branch or rate fit, and keep the full first round. A remote subtree can become competitive after a move. A full final scan alone does not guarantee the same sequence of batches.

> [!IMPORTANT]
> **Investigation required.** Compare the number of searched prunes, wall time, final likelihood and missed candidates per round against full scans at slack zero. Count the cost of the terminal scan, including the case where the local pass finds nothing. Test whether neighbourhood prioritisation actually helps before enabling it.

Use one thread and matching seeds on SARS-CoV-2, mpox and the smaller fixtures. Include an example in which a distant move becomes favourable after a rate update and check that the full scan finds it.
