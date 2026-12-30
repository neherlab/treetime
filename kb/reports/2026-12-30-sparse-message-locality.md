# What the downward sparse tables carry

This report covers 2026-12-30 at `eb39639d5`, which includes exact merging of newly missing downward tables. It asks why sparse messages still hold many ranged tables when only a few sites change along most branches. A small synthetic tree shows how missing ranges create distinctions and where they die. Censuses of the fitted seed 1 SARS-CoV-2 and mpox 500-tip trees, run on one thread with `opt_pars.nwk`, show where the downward tables are. The inherited tables found there follow a simple rule, and that rule applies to placing a pruned subtree as well. This report is related to the [stored group census](2026-12-30-spr-stored-groups.md), the [downward table proposal](../proposals/sparse-downward-tables.md) and the [locality plan](../proposals/sparse-profile-lifetimes.md).

> [!IMPORTANT]
> The round harness `load_tree` read alignments without the command line's default `--gap-fill only-terminal`. Leading and trailing gaps then stayed gaps, and [candidate_sites](../../packages/treetime/src/partition/marginal/sparse/vertex.rs) listed every position of such a range as an explicit row wherever a descendant had data, as described [below](#terminal-gaps-and-explicit-rows). The harness now fills terminal gaps. All data in this report use the fill. Harness measurements before this report, including the [stored group census](2026-12-30-spr-stored-groups.md) and the stage 1 numbers recorded first in the downward table proposal, lacked it. Command line runs and their profiles were not affected.

## A small tree

`print_missing_range_messages` in [test_locality.rs](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_locality.rs) builds `(((A,B)n1,(C,D)n2)n3,((E,F)n4,(G,H)n5)n6)root` from eight copies of `ACGTACGTAC` under JC69. Tip A has no data at positions 2 to 5, C at 3 to 6 and D at 5 to 8. Every branch has the same length, 1e−2, 1e−3 or 1e−4. The total length is set to 30,000 so that a 10-site partition does not raise the shortest branch to 1e−4. The test prints every directed message by position, with the source of each row and its off-reference mass, 1 − p(reference). Under JC69 every row is (1 − 3e, e, e, e), so this one number describes the row.

At L = 1e−3:

| Message | Default off mass | Exceptions |
| --- | ---: | --- |
| n1 → n3, upward | 3.3e−7 | 1.0e−3 over A's missing range |
| n3 → root, upward | 3.3e−7 | 2.0e−3 at site 5, where A, C and D lack data; 6.7e−7 and 1.3e−6 where one or two tips lack data |
| n6 → n4, downward | 6.7e−7 | 1.3e−6 and 1.0e−6 at sites 5 and 6 |

Three kinds of difference appear.

1. **No evidence on one side.** Where a whole side of a vertex lacks data, the off mass is first order in the branch length. This is genuine uncertainty.
2. **One of several children without data.** A propagated child contributes about L/3 per off state, so the off mass of a binary product is about L²/3. Without one child the product doubles that mass or more. The difference keeps a relative size of order one along a path. It shrinks to a fraction of a percent only where another child adds evidence to the product. At L = 1e−2 the tables for sites 5 and 6 still reach tips E to H, but there they differ from the default by 0.7% and 0.3%. The absolute rule keeps such a difference while L²/3 exceeds 1e−8, that is for L above about 1.7e−4. At L = 1e−4 everything folds after one vertex. When a partner row supports another state, the site likelihood scales with the off mass, so these differences matter.
3. **Identical rows split into separate tables.** In n3 → n2 the tables for site 2, sites 3 to 4 and site 5 have bitwise identical rows. `msg_to_child` passes the receiving child's upward tables and missing ranges to `vertex_product` as a layout. The [vertex](../../packages/treetime/src/partition/marginal/sparse/vertex.rs) splits groups on it, although it does not enter the product. Edge pairing relies on this alignment. Identical neighbouring pieces fold only into the default.

Distinctions therefore end where other evidence joins a product at a node. The number of edges does not decide it.

## Identical tables in the data

`measure_identical_tables_on_data` in [test_rounds_data.rs](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_rounds_data.rs) groups the tables of each message by their rows. The representatives within tolerance come from a greedy comparison in table order, so they are an estimate.

| | Messages | Tables | Equal to the default, exactly or within tolerance | Exact duplicates of another table (adjacent to it) | Representatives within tolerance |
| --- | ---: | ---: | ---: | ---: | ---: |
| SARS-CoV-2, up from internal nodes | 194 | 504 | 0 / 0 | 4 (0) | 471 |
| SARS-CoV-2, down into internal nodes | 194 | 2,146 | 29 / 658 | 275 (170) | 897 |
| SARS-CoV-2, down into leaves | 500 | 7,992 | 224 / 3,516 | 846 (505) | 2,375 |
| Mpox, up from internal nodes | 197 | 384 | 0 / 0 | 0 | 372 |
| Mpox, down into internal nodes | 197 | 2,583 | 99 / 651 | 728 (585) | 561 |
| Mpox, down into leaves | 500 | 8,932 | 360 / 3,549 | 2,644 (2,283) | 1,252 |

Upward messages from leaves have no tables. Upward tables are almost all distinct vectors. Downward messages carry two to seven times as many tables as distinct vectors.

## Where the downward tables are

`measure_no_data_tables_on_data` classifies each downward table by the receiving child's missing ranges M(c) and the parent's M(p). Tables in M(c) minus M(p) are newly missing. Tables in M(p) are inherited.

| | SARS-CoV-2 into internal nodes | SARS-CoV-2 into leaves | Mpox into internal nodes | Mpox into leaves |
| --- | ---: | ---: | ---: | ---: |
| Newly missing, equal to the default | 29 | 224 | 99 | 360 |
| Newly missing, within tolerance | 629 | 3,292 | 552 | 3,189 |
| Newly missing, distinct | 94 | 164 | 174 | 761 |
| Inherited, all distinct from the receiving default | 915 | 3,998 | 953 | 3,628 |
| Sites in inherited tables | 6,026 | 34,202 | 365,476 | 1,191,289 |
| Observed, all distinct | 479 | 314 | 805 | 994 |

Between 69% and 96% of downward tables lie in the receiving child's missing ranges. Most newly missing tables carry the outgoing default's rows within tolerance. They exist so that their sites stay out of the default's counts. The distinct ones, 258 on SARS-CoV-2 and 935 on mpox, are short ranges of a few sites each. Inherited tables differ from the receiving default because they hold no sibling evidence. On mpox they cover more sites in messages into internal nodes than the observed tables do.

## Inherited rows and their source

[inherited_rows](../../packages/treetime/src/partition/marginal/sparse/forward.rs) restricts the parent's message, already propagated along the node's branch, to the node's missing ranges and renormalizes it. The counts do not change, because no state can change where the subtree has no data. A newly missing table on p → c therefore becomes an inherited table on every edge below an internal child c. At accumulated distance d below the boundary the row is T(d) · (the boundary row). It broadens towards the equilibrium frequencies and holds no evidence of its own. The boundary row is usually the default row of the boundary message. About five inherited tables per message into an internal node come from ranges whose missing data begins at different ancestors.

On these ranges the outside message at any point in a missing clade is exactly T(d) · (the boundary row). For a pruned subtree attached there the outside row is T(d + pendant) · (the boundary row). In the eigenbasis its value and its derivative along the edge have a closed form. After an accepted move the ranges gain evidence between the attachment and the boundary. The other subclades on that path stop inheriting.

## Pairing and counts

`measure_unaligned_downward_on_data` tests two ideas for removing the layout split.

- **Composition counts.** The parent's composition minus the child's, corrected for substitutions on the edge, matched the downward counts on M(c) for 79 of 2,776 edge states on SARS-CoV-2 and 673 of 2,788 on mpox. An internal node's composition is the composition of the child's sequence with the substitutions on the edge applied. It does not count the node's own observed sequence. Counts on arbitrary ranges come from `PathStates`. It walks towards the root collecting substitutions and indels. It reads cumulative root counts stored every 64 positions and corrects them for those mutations and for explicit sites.
- **Merging observed tables.** Merging the observed downward tables into internal nodes at tolerance reduces them from 479 to 256 on SARS-CoV-2 and from 805 to 188 on mpox. It would make 72 of 271 upward pairings partial on SARS-CoV-2, covering 2,093 sites, and 113 of 170 on mpox, covering 51,218 sites. Nobody holds counts for these sites. Without merging none are partial. Messages into leaves have no upward tables to pair with.

The audit of readers that assume alignment or read missing tables:

| Reader | Requirement |
| --- | --- |
| [Edge pairing](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs) | Each downward table lies in one upward region, found from its first position. Missing tables are skipped but must stay out of the default's counts. The default pairs with upward tables by subtracting the child's counts. |
| [unobserved_log_lh](../../packages/treetime/src/partition/marginal/sparse/forward.rs) | Rows and counts of missing tables, for the child's node log-likelihood only. |
| [MissingRows::within and restrict](../../packages/treetime/src/partition/storage/sparse.rs) | Every table lies wholly inside or outside the restricted ranges. They serve inheritance. |
| `list_child_sites`, reconstruction, `group_specs`, `site_rows` | Lookups by position. `list_child_sites` takes counts out of a table. |
| [SPR walk](../../packages/treetime/src/partition/marginal/sparse/placement.rs) | No first-position lookups. `product` builds its vertex with `no_data: &[]`, so every walk product forms groups over the inherited and newly missing ranges of the downward messages it carries. |

## Walk products

`measure_walk_missing_ranges_on_data` runs one first search round on one thread. Test builds tag each walk product by kind and time it, and `combine_messages` counts its group specs by the number of operands with data.

| Product kind | SARS-CoV-2 time | Specs with one operand with data | Mpox time | Specs with one operand with data | Mpox explicit rows per product |
| --- | ---: | ---: | ---: | ---: | ---: |
| Division of a target from the full product | 0.86 s | 37% | 4.18 s | 52% | 533 |
| Attachment | 0.39 s | 51% | 2.30 s | 28% | 58 |
| Full log product | 0.13 s | 14% | 2.96 s | 0.1% | 301 |
| Narrow product | 0.18 s | 28% | 2.62 s | 1.0% | 139 |
| Search in all | 2.35 s | | 14.8 s | | |

Division work concentrates on the widest node. On mpox the root, a polytomy of 117 children whose edges carry 269 substitutions, holds 97% of the division rows: 18,167 divisions of 587 candidate rows each, of which 43 stay explicit. On SARS-CoV-2 a node of 33 children holds 42%. Its divisions evaluate 212 rows and keep 27. Full log products at wide mpox nodes enumerate about 1,860 groups each and keep nearly all of them. Groups with one operand with data are a modest share of search time on SARS-CoV-2 and a small one on mpox.

## Terminal gaps and explicit rows

Without the gap fill, 6,477 of the 6,536 explicit rows in one mpox upward message lay inside a child's missing ranges, in runs over positions 0 to 352 and 190,617 to 197,209. Most sequences carry `-` there. Fitch made the ancestors gaps, and a descendant with data appeared to carry sequence no ancestor had. `candidate_sites` turns every gapped position with data below into its own candidate site. The rows travelled through every ancestor and across a branch with 579 substitutions to the root. There 2,841 explicit rows arrived from the children, against 404 with the fill. The first-round search took 32.6 s against 15.6 s. The expansion remains reachable with `--gap-fill none`, genuine long insertions and internal gap runs. See the [issue](../issues/M-sparse-gapped-ranges-expanded-into-sites.md).

## Where this leaves the proposals

Stages 2 and 3 of the [downward table proposal](../proposals/sparse-downward-tables.md) were deferred on storage grounds. The measurements above put their value in the search. Newly missing ranges would become counts on the boundary default's rows, with exceptions kept as tables. Inherited ranges would become a reference to that boundary plus the accumulated distance. Walk products could then leave missing ranges out and score them from the boundary. That serves placement into missing clades more than speed: the [walk measurement](#walk-products) puts groups with one operand with data at a modest share of the search. The larger cost is the division work at wide nodes. Partial missing patterns among a vertex's children are a separate cost, addressed by the [missing-factor proposal](../proposals/sparse-fold-missing-factors.md).
