# Locality of the sparse SPR walk

Stage four of the [likelihood SPR proposal](../proposals/likelihood-spr-refinement.md#scaling-and-work-order)
asks how much work one prune does, how much of that work changes
anything, and how far from the stay the best candidate lies. The
[measurement driver](../../packages/treetime/src/partition/marginal/sparse/placement/walk/measure.rs)
answers the first three on real trees; this report records what it
measured and what the numbers decide.

## How the numbers were taken

The driver fits one ordinary tree with JC69 at the supplied branch
lengths, then walks every selected cut against that one fit. It walks
each cut twice: once without the counters, for the time, and once with
them, for the rows, since the row census costs the same order as the
products it inspects. Cuts are a reproducible sample stratified by
clade size in octaves; a different prune budget selects a different
sample, so samples are comparable within a dataset only at the same
budget. Release build, one Rayon thread, no length fitting, one
partition, no acceptance. Quantiles are over prunes.

The [locality tests](../../packages/treetime/src/partition/marginal/sparse/placement/walk/locality_tests.rs)
certify the counters these tables rest on: that traversal work depends
on the neighborhood and not on the tree, that the fit is unchanged
after a completed, cancelled or failed walk, that a larger radius only
adds trials, that an uninformative cut changes no row, and that both
product methods change the same rows.

The row census compares every outgoing message with the fitted message
it replaces, in the same reference, and sorts each row three ways. A
row with a counterpart of the same identity and value is unchanged. A
row whose positions the other message gives the same profile through a
default or a group of its own is **regrouped**: the evidence is the
same and only its representation moved. Anything else is **changed**.
The separation matters: cutting an all-unknown clade changes no row
but regroups many, because the clade owns partial groups in the fit
that the product has no reason to keep. Without it every such cut would
read as a complete rewrite.

## Work per prune does not depend on the tree

Dengue, radius two, 32 cuts per tree, one alignment of 10,723 sites.
Four trees of the same population at increasing density.

| Tips | µs median | µs p90 | µs max | edges median | peak path substitutions median |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 100 | 17,945 | 55,519 | 76,127 | 6 | 221 |
| 457 | 13,407 | 65,766 | 78,269 | 8 | 156 |
| 971 | 6,686 | 28,937 | 86,957 | 8 | 112 |
| 1,954 | 6,134 | 17,198 | 84,146 | 6 | 68 |

Per-prune cost does not grow with the tree; it falls, because denser
sampling shortens the branches a cut has to carry, and the path
substitutions the walk composes fall with them. The maximum is flat at
about 80 ms and belongs to cuts of large clades with long paths. The
sweep term of the proposal's budget holds on this evidence: there is no
full-tree term per prune.

## Cost grows with the radius, roughly per visited edge

mpox/clade-ii/2000 (1,989 tips, 197,209 sites) and ebola/362 (362
tips), 32 cuts, fresh products.

| Radius | mpox edges | mpox µs median | mpox µs max | ebola edges | ebola µs median | ebola µs max |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 4 | 2,199 | 13,555 | — | — | — |
| 2 | 8 | 3,633 | 27,779 | — | — | — |
| 3 | 14 | 6,147 | 45,300 | 16 | 3,155 | 8,769 |
| 4 | 24 | 10,459 | 60,804 | 24 | 4,171 | 9,745 |
| 5 | 36 | 15,139 | 80,277 | 36 | 5,821 | 13,628 |
| 6 | 48 | 21,208 | 100,337 | 48 | 8,171 | 17,564 |

Time tracks visited edges at roughly 0.4 ms an edge on mpox and 0.17 ms
on ebola, flat across radii. Live frames never exceeded the radius and
peak path substitutions stayed in the tens, except for one mpox cut at
637 across radii three to six.

## Row locality: everything changes next to the cut, nothing beyond

Changed positions over inspected positions, by distance from the stay.
A position is inspected once on each side, since a row has to be built
where the fit lacks one and removed where the product drops one.

| Distance | ebola/362 | rsv/a/1000 | mpox/2000 | dengue/2000 |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 0.93 | 0.98 | 0.99 | 1.00 |
| 2 | 0.28 | 0.67 | 0.006 | 0.82 |
| 3 | 0.002 | 0.037 | 0.000 | — |
| 4 | 0.000 | — | 0.000 | — |
| 5 | 0.000 | — | 0.000 | — |

At the first step the walk changes everything it touches. Beyond the
second step it changes essentially nothing: at radius six on mpox, 78
of every 1,000 inspected positions changed, and the share at distance
six alone was 2,232 of 209 million. The decay is set by divergence per
branch, not by size: dengue, the most divergent alignment here, still
changes 82 percent of positions at distance two, while mpox is down to
0.6 percent at the same distance.

This is the measurement stage five was waiting on, and it points away
from the scheme the proposal expected. The savings are not in updating
changed rows more cleverly; they are in not recomputing unchanged
messages at all. A propagation stop could reuse fitted messages while the walk continues
scoring targets and composing histories. The position fractions alone
cannot tell us how many complete messages qualify. In particular the
census samples the first range start for unmatched partial groups and
classifies a missing default counterpart as regrouped. Reuse needs a
comparison on a common refined layout with matching coverage, origins,
references and multiplicities, plus validation against full propagation. Incremental row
updates are the harder machine for the smaller half of the problem.
Neither is worth building until the sweep measurement in stage five
shows what the search costs with filtering and length fitting in place.

## Factor replacement rarely runs on these fits

| Dataset | Radius | Frames | Replacement attempted | Fell back | Masked |
| --- | ---: | ---: | ---: | ---: | ---: |
| rsv/a/1000 | 1 | 56 | 1 | 0 | 55 (0.98) |
| rsv/a/1000 | 3 | 241 | 2 | 0 | 239 (0.99) |
| mpox/2000 | 3 | 229 | 0 | 0 | 229 (1.00) |
| ebola/362 | 3 | 378 | 0 | 0 | 378 (1.00) |

A frame is masked, and takes fresh products without attempting
replacement, whenever its vertex or any child carries a missing range.
On real alignments that is nearly every frame. Replacement and fresh
products therefore ran within a percent of each other in wall time on
every real dataset, and the 32-sibling factor count that motivated
replacement has no counterpart here. The degree threshold the proposal
asked for cannot be chosen from these runs, because the method under
test never ran. Stage five should either widen the gate to masked
frames or retire the method; keep the comparison until that is decided.

## Where the best candidate sits

**Correction (December 28).** The following historical table used the
best of the original split and both merged endpoints as its baseline.
It also broke exact ties in favor of the last visited candidate. See
[the stage five measurements](2026-12-28-spr-search.md) for the exact
stay and the nearest winner within tolerance.

Cuts with any candidate above the stay, and the distance of the best
one, over 32 cuts.

| Radius | mpox improving | mpox best by distance | ebola improving | ebola best by distance |
| ---: | ---: | --- | ---: | --- |
| 1 | 16 | 1: 16 | — | — |
| 2 | 16 | 1: 6, 2: 10 | — | — |
| 3 | 18 | 1: 6, 2: 5, 3: 7 | 10 | 1: 5, 2: 1, 3: 4 |
| 4 | 18 | 1: 6, 2: 5, 3: 2, 4: 5 | 10 | 1: 5, 2: 1, 3: 4 |
| 5 | 18 | 1: 6, 2: 5, 3: 2, 4: 4, 5: 1 | 10 | 1: 5, 2: 1, 3: 3, 5: 1 |
| 6 | 20 | 1: 6, 2: 5, 3: 2, 4: 4, 5: 1, 6: 2 | 10 | 1: 5, 2: 1, 3: 3, 5: 1 |

Half of mpox cuts and a third of ebola cuts have somewhere better to
go at fixed lengths and a fixed model. On ebola the search saturates by
radius three. On mpox it does not: every radius through six moved some
winner outwards, and two winners sat at the boundary of the widest
search. A radius cannot be chosen from these numbers alone, because
the gain here is the fixed-length budget of a single move and not the
realized gain of a sweep. What they do establish is that radius two is
too small on mpox and that the cost of going wider is linear in the
edges visited.

## Not measured

- Allocation volume and peak RSS per prune. The counters above measure
  scratch in the units the walk allocates it in, not bytes; bytes need
  the temporary jemalloc wrapper of the [cache
  measurements](2026-12-27-sparse-cache-scaling.md).
- Split alignments and codon partitions. The driver walks whatever
  partitions a fit carries, but these runs used one alignment each.
- Synthetic shape controls: ladders, stars, wide polytomies, and the
  separate doubling of alignment length, variable sites, missing runs
  and indel payload. The real trees above vary several of these at once.
- Folding disabled, the 20,000-tip seeds, and any comparison against
  ordinary optimization, which needs the sweep of stages five to seven.
