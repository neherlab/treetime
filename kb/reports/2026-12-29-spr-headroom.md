# How much likelihood an SPR refinement can win

2026-12-29, on the redesigned sparse messages (`sparse-redesign`, `accd73471`).

Before rebuilding the SPR search this measures what it could win: the likelihood a tree search
finds that the tree TreeTime is given does not have. Every tree is scored the same way, by
`treetime optimize --no-indels --tolerance 0.01` under JC69 with branch lengths refitted, so the
numbers on one dataset compare directly. IQ-TREE scores the same trees under its own JC with its
own lengths, as a check that the comparison is not an artefact of our fitting.

## The trees

- **ref** — the reference tree of the dataset.
- **pars** — the tree of our own parsimony builder, which is what a refinement would normally be
  handed.
- **iqdef** — IQ-TREE 3's own search from scratch (`-m JC`), the upper bound.
- **cmaple** — CMAPLE's own search, which is built for low diversity.

## What was measured

| dataset | ref | pars | cmaple | iqdef | iqdef − pars |
| --- | ---: | ---: | ---: | ---: | ---: |
| ebola, 362 tips | −37038.4 | −37032.8 | −37036.7 | **−37023.6** | **9.2** |
| rsv/a, 1000 tips | −248836.8 | −248840.5 | −250186.6 | **−248820.9** | **19.6** |
| mpox/clade-ii, 2000 tips | −338559.5 | **−338441.7** | — | — | — |

The last column is the headroom: what a search that reached IQ-TREE's answer would win over the
tree a refinement starts from.

## What it says

- **There is headroom, and it is modest.** Nine log units on ebola, twenty on rsv. An earlier
  report measured about 1.5 on *supplied* trees ([2026-12-28-spr-search.md](https://github.com/neherlab/treetime/blob/fdd2f470d3ac980d2b36956f94db8d89c1248b2a/kb/reports/2026-12-28-spr-search.md));
  the difference is the starting tree, and it is the parsimony tree that a refinement is for.
- **Our parsimony builder is already good.** On ebola it beats the reference tree by 5.6, on mpox
  by 118. On rsv it is 3.7 behind. So a refinement is not fixing a bad tree, it is closing a small
  gap to the best tree anyone finds.
- **CMAPLE did not help.** It is 4 behind the parsimony tree on ebola and 1346 behind on rsv, and
  it could not run on mpox at all: its build has a `LengthType` too narrow for a 197 kb genome,
  as it is for lassa.
- **mpox is open.** IQ-TREE's search from scratch was stopped after an hour and a quarter of CPU,
  still at −338680 after one iteration, 240 behind our parsimony tree. sc2 was not measured. Both
  would cost hours to days; the two datasets above are enough to decide to build the search.
- IQ-TREE's own scores of the same trees agree with ours to about 0.1 log units everywhere except
  mpox's reference tree (31) and rsv's parsimony tree (7.8), where its lengths differ from ours.

## What it means for the rebuild

Ten to twenty log units is worth having but will not pay for an expensive search. The cost of the
walk decides whether the refinement is worth running at all, which is why the parsimony filter
comes before the likelihood and why the filter has to be cheap:
[kb/proposals/likelihood-spr-refinement.md](https://github.com/neherlab/treetime/blob/82ac392bed0aba6d56970108f5b9b1998535f371/kb/proposals/likelihood-spr-refinement.md).

The gain also has to be measured again once the search exists, against these same numbers: a
refinement that wins two of the nine log units on ebola is not worth its cost.
