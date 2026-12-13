# Regraft walk gathers the listed sites of every insertion anew

After the site table and the binary search in `range_contains`, a round of the regraft walk takes 4.6 s on ebola/362 and 9.9 s on rsv/a/1000 ([kb/reports/2026-12-12-sparse-regraft-walk-prototype.md](../reports/2026-12-12-sparse-regraft-walk-prototype.md), section "Cost"). The largest remaining parts are building the site table of each insertion, which gathers the listed sites of three messages from scratch, and the walk's combinations of the messages it carries. The listed sites of an insertion could be derived from those of the carried messages, and `expQt` could be cached per branch length.

## Location

`struct KeyedSiteTable` and `fn combine_keyed()`: [`packages/treetime/src/partition/marginal/sparse/attach.rs`](../../packages/treetime/src/partition/marginal/sparse/attach.rs)
