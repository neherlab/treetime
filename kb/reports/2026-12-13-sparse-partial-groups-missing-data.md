# Sparse messages: partial groups for sites without data in some children

## Problem

The sparse backward pass listed every site where some child of a node has no data (N runs, gaps, terminal gaps filled with N) as an explicit site of the node's message, because the product over the children differs there from the shared profile of the state. On alignments with much missing data most explicit sites came from this listing: on mpox/clade-ii/500 and sc2/2844 the listing more than doubled time and tripled memory.

## Variants measured

`treetime optimize --representation sparse` with merges, hoists, collapses and indels off, `--keep-root`, `-j 6`, against the listing ("exact"). "Exact cost" is the log-likelihood lost when the tree of the variant is rescored by the exact code.

1. **Fold everything.** Do not list the sites; take the default profile. The log-likelihood of the start tree is off by −172 (ebola) to −2549 (lassa) nats, and the branch lengths move by 2% (median, lassa). Rejected.
2. **Keep at the node, fold at the parent.** The node keeps the sites with only some children's data as a group; the parent combines them exactly once, then folds. The log-likelihood is off by up to −3.5 nats (lassa), and the speed gain is small.
3. **Partial groups folded within the fold tolerance (adopted).** A message carries `partial: PartialGroups`: ranges with one shared profile per state, the product over the children with data. When the messages are combined at the parent, a group folds into the default profiles only when its profile matches them within `FOLD_RELATIVE_TOL`, the bound that folds single sites, so the approximation has one controlled bound. At its own node a group with a missing child was kept whatever its profile; the table below measures this version. A group lookup is a binary search on a sorted range index.
4. **Variant 3, with the fold tolerance also at the group's own node (adopted).** A group with a missing child folds at its node when its profile is within the fold tolerance of the default profiles; its own product still counts in the log-likelihood. Such groups fold where many children agree, at polytomies; see [Fold at the own node](#fold-at-the-own-node).

| Dataset | Time exact → groups (s) | Memory exact → groups (MB) | Final logL − exact | Exact cost | Branch lengths, median rel. diff |
|---|---|---|---|---|---|
| ebola/362 | 0.91 → 0.49 | 155 → 95 | 0.000 | 0.000 | 6e-14 |
| dengue/500 | 0.94 → 0.89 | 230 → 197 | 0.000 | 0.002 | 2e-12 |
| rsv/a/1000 | 2.00 → 1.32 | 483 → 237 | 0.000 | 0.000 | 2e-12 |
| lassa/L/200 | 1.62 → 1.80 | 300 → 294 | −0.001 | 0.066 | 2e-7 |
| sc2/2844 | 6.36 → 5.13 | 1026 → 549 | 0.000 | −0.10 | 6e-14 |
| mpox/clade-ii/500 | 10.26 → 4.63 | 1632 → 440 | 0.000 | −0.16 | 2e-13 |

All sparse-against-dense tests pass at their previous tolerances (1e-10 on the missing-data cases), and no tolerance needed loosening. With the unconditional fold of variant 2, the same tests deviated by 0.01 to 1.7 nats on trees of 10 to 100 nats.

Lassa keeps many groups (up to 126 per node, 625 ranges) and gains nothing in time. Before the range index it was 20% slower than exact. The likely remaining cost is counting the states of the group ranges per combination, which is linear in the range length; it was not profiled.

## Bookkeeping that the groups need

Counts, the pairing of the groups of the two messages of an edge, the division in the forward pass with its log-likelihood correction, and the mixture exception are described in [kb/algo/ancestral.md](../algo/ancestral.md) under "Partial groups" and "Forward pass". `fn fixed_pairs()` ignores overlaps of the groups of the two messages of an edge; the size of that approximation was not measured.

## Fold at the own node

The groups that variant 3 keeps at their node by the number of children with data, per backward pass, `optimize --max-iter 1`; "carried up" are groups of the children's messages where no child is missing, which variant 3 already folds within the tolerance:

| Dataset | Exactly 1 child with data | 2 or more children with data | Carried up |
|---|---|---|---|
| mpox/clade-ii/500 (binary, root of 3) | 1,706 groups, 1.69M sites | 3 groups, 3k sites | 4,787 groups |
| sc2/2844 (210 polytomies of up to 31 children) | 7,490 groups, 782k sites | 4,208 groups, 170k sites | 10,888 groups |

Two ways to drop groups at polytomies, against variant 3, same settings as the table above:

| Variant | sc2/2844 time, memory | Start logL − variant 3 | Final logL − variant 3 | Exact cost | Branch lengths, max rel. diff |
|---|---|---|---|---|---|
| Fold every group with 2 or more children with data | 4.19 s, 386 MB (from 5.13 s, 549 MB) | −32.0 | −28.4 | 2e-6 | 7e-5 |
| Variant 4: fold within the tolerance at the own node | 4.28 s, 414 MB | 3e-8 | 8e-9 | 3e-8 | 3e-9 |

Folding by the count of children leaves the branch lengths but shifts the reported log-likelihood by about 30 nats, which a search that compares trees by their log-likelihood would read as a difference between topologies. Variant 4 keeps the log-likelihood within the fold accuracy. Against variant 3 on the other datasets: lassa/L/200 1.61 → 1.51 s and 300 → 286 MB, with the final log-likelihood 2.4e-5 lower and branch lengths within a relative 4.5e-5; ebola/362, dengue/500, rsv/a/1000 and mpox/clade-ii/500 unchanged within 1e-8.

## Not a bug: the ebola leaf with a 5e-9 branch

A per-edge check on raw ebola showed one leaf edge whose objective change differed from the recomputed tree by 2.35 nats, in the exact code too. The leaf's branch length is 5e-9, below the minimum branch length that the passes clamp to, and the check evaluated the objective at the unclamped length. Every other edge agrees to 7e-4 nats.
