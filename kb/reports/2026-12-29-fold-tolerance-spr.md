# Fold tolerance and the cost of the SPR search

2026-12-29, on `sparse-spr` at `3e03a8b68`. Prompted by [spr-staged-folding.md](../proposals/spr-staged-folding.md): can coarser folding make the SPR search cheaper? The answer depends almost entirely on the relative limit of the [folding rule](../decisions/sparse-fold-relative-tolerance.md). With the relative limit off and an absolute limit of `1e-8`, both datasets give the same moves and the same tree as the standard rule, with the search 30 % to 72 % faster. The rule fails three of 870 accuracy tests that way, one of them by design.

## Setup

- **Data:** ebola (362 tips) and rsv/a (1000 tips, 15,225 sites), the branch-length-optimised parsimony trees of the [rounds report](2026-12-29-spr-rounds.md).
- **Runs:** `treetime optimize --spr --no-indels --model jc69 --representation sparse --tolerance 0.01 -j 1 --no-collapse-short-branches --no-merge-shared-mutations --no-hoist-reversions`. The fold tolerance came from a temporary environment override of `FoldTolerance::default()`, not committed, so it applied to the whole run: passes, rounds, acceptance and length fits.
- **Scores:** final trees rescored by IQ-TREE 3 with lengths refitted (`iqtree3 -te <tree> -m JC -keep-ident -blmin 1e-10`), and compared by their splits with the standard tree.
- **Message counts:** the ignored tests `measure_table_merging_on_data` and `measure_rows_towards_children_on_data` in `__tests__/test_rounds_data.rs`, on the stored messages after one pass at the standard rule.

## Runs at different tolerances

Search is the time per round to find and choose candidates, from `-v -v`. IQ-TREE scored IQ-TREE's own trees at −37023.43 (ebola) and −248820.83 (rsv).

| dataset | relative | absolute | search per round | wall | peak MB | first pass | moves | IQ-TREE | splits vs standard |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| ebola | 1e-3 | 1e-9 | 3.5 s | 18.6 s | 87 | −37032.82 | 7 | −37021.7887 | standard |
| ebola | 0.1 | 1e-6 | — | 18.5 s | 84 | −37032.82 | 7 | −37021.7887 | identical |
| ebola | 0.5 | 1e-3 | 3.0 s | 14.8 s | 82 | −37032.82 | 6 | −37021.7887 | one zero-length split |
| ebola | 10 | 1e-3 | 2.2 s | 10.0 s | 86 | −37034.29 | 12 | **−37029.96** | 4 to 5 real splits |
| ebola | off | 1e-6, 1e-7, 1e-8 | **0.96 s** | **5.6 s** | **49** | −37032.82 | 7 | −37021.7887 | identical |
| rsv | 1e-3 | 1e-9 | 13.6 s | 63.2 s | 164 | −248840.47 | 22 | −248817.7307 | standard |
| rsv | 0.1 | 1e-6 | — | 56.7 s | 148 | −248840.47 | 22 | −248817.7307 | identical |
| rsv | 0.5 | 1e-3 | 10.1 s | 55.5 s | 187 | −248840.91 | 60 | −248817.7307 | 30 zero-length, 1 real |
| rsv | 10 | 1e-3 | 6.2 s | 36.0 s | 127 | **−248942.0** | 213 | **−248824.42** | about 10 real |
| rsv | off | 1e-6 | 7.9 s | 44.3 s | 134 | −248840.53 | 76 | −248817.7308 | 48 zero-length, 1 real |
| rsv | off | 1e-7 | 8.7 s | 46.8 s | 156 | −248840.49 | 48 | −248817.7307 | 24 zero-length, 1 real |
| rsv | off | **1e-8** | **9.5 s** | **45.4 s** | **113** | −248840.47 | 22 | −248817.7307 | **identical** |

- **Loosening the absolute limit alone does nothing.** The relative limit binds, as the sweep in the decision note found above `1e-6`.
- **A large relative limit with a coarse absolute limit breaks the likelihood.** At relative 10 and absolute `1e-3` the first pass is off by 1.5 (ebola) and 100 (rsv), the search acts on noise, and the trees are worse: ebola keeps 2.9 of the 10.9 log units the standard refinement wins and misses the move worth 8.26.
- **The relative limit off, with a fine absolute limit, is both fast and exact here.** At `1e-8` both datasets reproduce the standard run move for move. Coarser absolute limits add spurious candidates on rsv (204 instead of 35 at `1e-6`). The search then accepts extra moves, nearly all of them resolving polytomies at zero length, and spends about 2.7 s per rejected batch, but reaches a tree IQ-TREE scores the same.
- Run-to-run timing varies by a few percent.

## Where the rows are

Rows in the stored messages towards children, after one pass at the standard rule, by the origin of their site:

| origin | ebola | rsv |
| --- | ---: | ---: |
| listed by the child, or a substitution on its edge | 7,108 (8 %) | 139,439 (25 %) |
| a row or substitution of a sibling branch | 22,838 (27 %) | 134,939 (25 %) |
| a substitution on the parent edge | 1,061 (1 %) | 20,744 (4 %) |
| none of these: inherited from further away | 53,053 (63 %) | 251,244 (46 %) |

- Messages towards children carry most rows: 164 per message on ebola against 12 towards parents, 318 against 65 on rsv.
- Most inherited rows differ from the shared row of their state by a log ratio above 10 in some state: 34,135 on ebola, 65,222 on rsv. Many differ by at most `1e-9` in absolute terms: 23,200 (44 %) on ebola, 64,007 (25 %) on rsv. These are rare-state differences that have faded in absolute terms but not relative to the tiny probability of the state. Of the rows of sibling branches, 74 % on ebola and 36 % on rsv differ by at most `1e-9`.
- About 15k inherited rows on ebola pass the relative limit but not the absolute one: common-state differences between `1e-9` and about `1e-3` times the probability.

## Shared tables

Shared tables per stored message, and what merging tables with each other by value would leave: tables sorted by the log of one diagonal entry, each compared with the representative of a merged set within the relative limit of the key, profiles compared at the standard rule on the states both hold, counts summed. Tables inside the child's no-data ranges (kept by `preserve`) merged only with each other.

| | rows | tables | table profiles | ranges | after merging: tables / profiles / ranges |
| --- | ---: | ---: | ---: | ---: | ---: |
| ebola, towards parents | 6,113 | 596 | 2,384 | 4,138 | 405 / 1,620 / 3,641 |
| ebola, towards children, kept | — | 3,167 | 13,694 | 10,644 | 1,790 / 8,186 / 8,585 |
| ebola, towards children, other | 84,060 | 4,144 | 16,576 | 33,805 | 1,579 / 6,316 / 24,021 |
| rsv, towards parents | 112,034 | 1,618 | 6,472 | 4,783 | 1,394 / 5,576 / 4,575 |
| rsv, towards children, kept | — | 2,942 | 11,768 | 5,796 | 2,072 / 8,288 / 4,930 |
| rsv, towards children, other | 546,366 | 4,014 | 16,056 | 9,859 | 2,620 / 10,480 / 8,239 |

Merging would halve the table profiles on ebola and cut a third on rsv, but tables are 26 % of the payload of messages towards children on ebola and 5 % on rsv: about 14 % and 2 % of the payload. The effect on the groups of the products that read merged tables was not measured. Merging keeps the counts, so the children need not recount, and adds no ranges.

## Accuracy tests without the relative limit

The sparse, storage, ancestral, transition-count, topology, regraft and rounds tests, 870 in all, with the relative limit at 10,000:

| test | absolute `1e-8` | absolute `1e-6` |
| --- | --- | --- |
| `test_missing_sibling_outside_odds` | fails: log odds −30.13 against −26.24 dense | fails |
| `..._agree_on_likelihood_with_default_folding`, budget `1e-6` | fails: off by 1.07e-6 | fails: off by 2.0e-6 |
| `test_prop_marginal_dense_sparse_gap_free_consistency`, relative `1e-14` | fails: off by 2.7e-9 | fails |
| `test_sparse_reroot_every_internal_node_and_back` | passes | fails |
| `test_root_polytomy_sparse_matches_dense`, long branches | passes | fails |

- The sibling-odds test is the case the relative limit was introduced for: a probability of about 4e-12 beside a missing sibling. Without the relative limit, probabilities below the absolute limit can be off by any factor. Above it the error stays below the absolute limit, under 1 % for probabilities above `1e-6`.
- The likelihood budgets were set for the current rule; at `1e-8` they fail narrowly.

## What it means

- The search cost the staged-folding proposal targets is real, but it lies in rare-state rows that only the relative limit keeps. A coarse first cycle with the current rule saves at most about a quarter of the search, and a coarse relative limit breaks the likelihood. The staged schedule is not worth building in that form.
- Dropping the relative limit with an absolute limit of `1e-8` gave the same refinement on both datasets, 30 % to 72 % faster per round with 31 % to 45 % less memory. It changes the accuracy contract for the posteriors of rare states.

## Open

- Revisit the accuracy tests and the decision note with a view to dropping the relative limit: which tests assert rare-state probabilities that no output needs, and what budget an absolute limit of `1e-8` should meet. Check lassa and sc2, where the decision note found the rare-state evidence mattered.
- Until then, an absolute-only rule could apply to the refinement alone, through the `fold` setting of each partition, with the final phase rebuilding its messages at the standard rule.
- Merging shared tables by value, if tables matter more on other datasets than on rsv.
