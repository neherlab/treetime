# Sparse backend after the insertion model: reference-tree benchmark

Measures the sparse marginal backend at `5a4bec45f` against `9015dd2e0`, the
commit before [insertions started independent substitution
histories](../proposals/insertion-substitution-origins.md), on the reference
trees of ebola/362, mpox/clade-ii/2000 and lassa/L/500. Branch-length
optimization and regrafting ran as separate commands so their costs stay
distinguishable.

## Historical protocol

The commands below used the two benchmark revisions. The current optimizer
no longer supports mode `reg` or its two regraft flags. The profiling results
and recommendations describe the implementations measured here, including
the [retired likelihood SPR walk](../proposals/likelihood-spr-refinement.md).

Machine: 8 cores, 30.5 GB, otherwise idle, one job at a time. Both binaries are
release builds with the repository's own flags, built from the same target
directory.

```
treetime optimize --config <dataset>/optimize.yaml --representation sparse \
  -j 8 --verbosity debug --output-all <dir>          # mode `opt`
treetime optimize --config <dataset>/optimize.yaml --representation sparse \
  -j 8 --verbosity debug --output-all <dir> \
  --regraft-radius 5 --regraft-slack 1               # mode `reg`
```

Five repetitions, the two binaries interleaved within each repetition. Tables
report the minimum and the median; peak RSS is the maximum over repetitions.
Every run exited 0.

Instrumentation is a separate build of `5a4bec45f` carrying counters and
nanosecond accumulators behind `TT_INSTRUMENT`; it is **not** in the tree. Its
overhead on lassa/L/500 `opt` is under 1.5 % (7.13/7.27/7.35 s against
7.04/7.28/7.34 s), and its counts are deterministic across runs. Accumulated
nanoseconds are summed over rayon threads, so they are shares of **CPU** time,
not of wall time; the CPU column gives the denominator.

## Wall time and peak RSS

| dataset | mode | base min | head min | Δ | base med | head med | Δ | base RSS | head RSS | Δ |
|---|---|---|---|---|---|---|---|---|---|---|
| ebola/362 | opt | 0.50 s | 0.43 s | **−14 %** | 0.56 | 0.51 | −9 % | 73 M | 69 M | −5 % |
| ebola/362 | reg | 2.91 s | 3.17 s | **+9 %** | 3.37 | 3.61 | +7 % | 74 M | 81 M | +10 % |
| lassa/L/500 | opt | 13.42 s | 7.17 s | **−47 %** | 14.67 | 7.52 | −49 % | 463 M | 473 M | +2 % |
| lassa/L/500 | reg | 25.17 s | 44.99 s | **+79 %** | 26.06 | 45.56 | +75 % | 469 M | 843 M | **+80 %** |
| mpox/2000 | opt | 26.95 s | 21.95 s | **−19 %** | 27.58 | 22.52 | −18 % | 816 M | 816 M | 0 % |
| mpox/2000 | reg | 77.54 s | 73.77 s | **−5 %** | 79.07 | 74.11 | −6 % | 816 M | 816 M | 0 % |

Branch-length optimization is faster everywhere, by a lot on lassa. Regrafting
is a wash on ebola and mpox and much worse on lassa.

The lassa `reg` figure mixes two effects, because the two arms do not do the
same amount of work. Splitting the log by phase:

| dataset | arm | regraft rounds | median round | branch-length iterations | median iteration |
|---|---|---|---|---|---|
| ebola/362 | base | 5 | 0.80 s | 7 | 0.05 s |
| ebola/362 | head | 5 | 0.92 s (+15 %) | 7 | 0.03 s (−40 %) |
| lassa/L/500 | base | 3 | 3.29 s | 9 | 2.33 s |
| lassa/L/500 | head | 6 | 6.45 s (**+96 %**) | 12 | 0.89 s (−62 %) |
| mpox/2000 | base | 11 | 2.68 s | 18 | 0.94 s |
| mpox/2000 | head | 11 | 2.77 s (+3 %) | 18 | 0.59 s (−37 %) |

So the lassa regression is two separate things: a regraft round that costs
twice as much, and twice as many rounds. The extra rounds are not extra search —
both arms report `no subtree moved (825 subtrees walked, 870 places scored)` in
every round, identically. The loop runs longer because the per-round
log-likelihood improvement decays more slowly under the new model
(−404796.2 → −404772.8 → −404771.3 → −404770.9 → −404770.8 → −404770.8) and so
takes longer to fall under the convergence threshold.

## Outputs

| dataset | mode | topology identical | tree length base → head |
|---|---|---|---|
| ebola/362 | opt | yes | 0.05410 → 0.05411 (+0.0 %) |
| ebola/362 | reg | yes | 0.05419 → 0.05420 (+0.0 %) |
| lassa/L/500 | opt | yes | 12.0278 → 11.9293 (−0.8 %) |
| lassa/L/500 | reg | yes | 12.0289 → 11.9292 (−0.8 %) |
| mpox/2000 | opt | yes | 0.02906 → 0.02883 (−0.8 %) |
| mpox/2000 | reg | **no** | 0.02955 → 0.02931 (−0.8 %) |

Branch lengths move by under a percent in total, in the expected direction: an
insertion no longer inherits a profile across its origin, so the branch that
carries it no longer pays for a transition it never made. Log-likelihoods are
not comparable across the arms, because the model changed. The only topology
change is mpox under regrafting, which is the one dataset here where subtrees
actually move.

## Instrumentation

CPU shares, with the run's total CPU seconds as the denominator.

| dataset | mode | CPU | prepare waste | `FitchCounts::build` | screening | group loop | explicit loop | attach counting | `KeyedSiteTable` |
|---|---|---|---|---|---|---|---|---|---|
| ebola/362 | opt | 1.5 s | 0.7 % | 0.5 % | — | 13.1 % | 3.2 % | — | — |
| ebola/362 | reg | 23.9 s | 0.1 % | 0.1 % | 0.4 % | 8.6 % | 1.5 % | 6.7 % | 17.9 % |
| lassa/L/500 | opt | 43.1 s | 0.9 % | 0.3 % | — | 7.3 % | 16.5 % | — | — |
| lassa/L/500 | reg | 322.3 s | 0.2 % | 0.1 % | 1.0 % | 2.8 % | 5.1 % | **31.2 %** | **35.1 %** |
| mpox/2000 | opt | 75.5 s | 0.1 % | 0.3 % | — | 19.2 % | 0.6 % | — | — |
| mpox/2000 | reg | 449.3 s | 0.1 % | 0.3 % | 1.0 % | 15.6 % | 0.9 % | 8.5 % | 19.7 % |

### `ProfilePath::new` on cache hits

`FitchCounts::prepare` built a fresh `ProfilePath` and compared it with the
cached path. On a cache hit it discarded the new path. Building the path
accounted for nearly all the validation cost.

| dataset | mode | prepares | hits | validation | of it, thrown away | comparison |
|---|---|---|---|---|---|---|
| ebola/362 | opt | 7 | 5 | 16.3 ms | 11.1 ms | 0.6 ms |
| ebola/362 | reg | 12 | 9 | 30.9 ms | 22.7 ms | 1.1 ms |
| lassa/L/500 | opt | 9 | 7 | 512.9 ms | 385.3 ms | 4.9 ms |
| lassa/L/500 | reg | 15 | 13 | 884.7 ms | 748.6 ms | 9.3 ms |
| mpox/2000 | opt | 10 | 4 | 162.9 ms | 65.5 ms | 2.1 ms |
| mpox/2000 | reg | 31 | 17 | 598.6 ms | 318.7 ms | 10.3 ms |

Against the builds those hits avoid, at the run's own mean build cost:

| dataset | mode | spent on hits | build avoided | net |
|---|---|---|---|---|
| ebola/362 | opt | 11.1 ms | 5 × 3.6 = 18.3 ms | +7 ms |
| lassa/L/500 | opt | 385.3 ms | 7 × 60.6 = 424 ms | **+39 ms (0.1 % of CPU)** |
| lassa/L/500 | reg | 748.6 ms | 13 × 58.4 = 759 ms | **+11 ms (0.003 % of CPU)** |
| mpox/2000 | opt | 65.5 ms | 4 × 42.9 = 172 ms | +106 ms |
| mpox/2000 | reg | 318.7 ms | 17 × 47.1 = 800 ms | +481 ms |

So the cache is not worth eliminating, but on lassa it is barely worth having:
validating costs within 3 % of what it saves. It pays on mpox because a build
there is cheap relative to a path. A cheaper validation — a generation counter
on the partition, say — would turn a wash into a saving, but the amount at stake
is a tenth of a percent, so this is not where to spend effort.

### `FitchCounts::build`

| dataset | mode | builds | total | per build | nodes | tree rows |
|---|---|---|---|---|---|---|
| ebola/362 | opt | 2 | 7.3 ms | 3.6 ms | 1 259 | 36 160 |
| lassa/L/500 | opt | 2 | 121.2 ms | 60.6 ms | 1 649 | 966 583 |
| lassa/L/500 | reg | 7 | 409.1 ms | 58.4 ms | 5 778 | 3 381 868 |
| mpox/2000 | opt | 6 | 257.4 ms | 42.9 ms | 19 954 | 1 122 606 |
| mpox/2000 | reg | 24 | 1 129.9 ms | 47.1 ms | 92 887 | 4 487 501 |

Rebuilding the index is 0.1–0.5 % of CPU everywhere. The persistent segment tree
does its job: lassa builds 587 rows per node, mpox 48, and a build stays near
50 ms across a 10× difference in node count. **This is not a cost worth
attacking.**

### Partial group sizes

| dataset | mode | groups | empty | singleton | reference sites | mean per group | kept | explicit sites |
|---|---|---|---|---|---|---|---|---|
| ebola/362 | opt | 93 355 | 0.8 % | **55.7 %** | 3 330 660 | 35.7 | 40 301 | 108 564 |
| ebola/362 | reg | 940 278 | 2.0 % | 53.8 % | 30 695 464 | 32.6 | 760 102 | 646 359 |
| lassa/L/500 | opt | 1 360 941 | **28.9 %** | **43.4 %** | 7 346 713 | **5.4** | 783 178 | 14 973 934 |
| lassa/L/500 | reg | 3 146 484 | 29.3 % | 43.2 % | 16 540 655 | 5.3 | 1 854 520 | 33 489 476 |
| mpox/2000 | opt | 6 059 216 | 0.0 % | 46.1 % | 445 464 708 | 73.5 | 2 489 655 | 865 825 |
| mpox/2000 | reg | 23 429 003 | 0.3 % | 30.0 % | 3 452 972 337 | 147.4 | 14 247 064 | 6 865 083 |

Between 30 % and 56 % of partial groups carry a single reference site. Each one
still computes, normalizes and compares a profile for every canonical state —
four profiles to cover one site, where an explicit site computes one. This is
[M-sparse-single-missing-sites-get-a-partial-group-instead-of-an-explicit-site](../issues/M-sparse-single-missing-sites-get-a-partial-group-instead-of-an-explicit-site.md),
measured.

Lassa adds a second case: **29 % of its groups carry no reference site at all**.
They exist because the coverage pattern changes there, and they still pay four
profiles for zero sites. Together, 72 % of lassa's groups cover one site or
none.

### Explicit versus grouped profile calculations

Throughput per reference site, `opt` runs:

| dataset | grouped | explicit | grouped advantage |
|---|---|---|---|
| ebola/362 | 3 330 660 sites / 197.2 ms = 16.9 M/s | 108 564 / 48.0 ms = 2.26 M/s | 7.5× |
| lassa/L/500 | 7 346 713 / 3 132.0 ms = 2.35 M/s | 14 973 934 / 7 116.1 ms = 2.10 M/s | **1.12×** |
| mpox/2000 | 445 464 708 / 14 479.2 ms = 30.8 M/s | 865 825 / 463.8 ms = 1.87 M/s | 16.5× |

This is the central result. **Grouping pays only in proportion to how large the
groups are.** On mpox, 73 sites per group buys a 16× saving and the group loop
is 19 % of CPU while carrying 99.8 % of the sites. On lassa, 5.4 sites per group
buys 12 %, and the group machinery costs essentially what the explicit path
costs — the arithmetic has been moved into a more complicated representation
without being made cheaper. Lassa consequently spends 16.5 % of CPU in the
explicit-site loop against 7.3 % in the group loop, the reverse of mpox.

So the answer to "where is the arithmetic spent" is dataset-dependent, and the
split follows group size, not genome length.

### Regraft screening preparation

`RegraftWalker::new` rebuilt the messages under intersected coverage when
any backward edge had origins (`screening_messages`: a full backward and forward
pass, plus a clone of the reconstruction).

| dataset | walkers | ran screening | walker setup | of it, screening | per round | share of wall |
|---|---|---|---|---|---|---|
| ebola/362 | 4 | **4** | 109.5 ms | 97.6 ms | 24 ms | 2.9 % |
| lassa/L/500 | 5 | **5** | 3 631.8 ms | 3 321.2 ms | 664 ms | **7.4 %** |
| mpox/2000 | 10 | **10** | 4 555.6 ms | 4 331.8 ms | 433 ms | **5.9 %** |

Two things matter here. First, the guard never fires: every walker on every
dataset runs screening, so "when any edge has origins" is, on real alignments,
"always". Second, the pass is sequential, so although it is only 1 % of CPU it
is 6–7 % of *wall* time and sits on the critical path of every round.

Its memory cost is larger than its time cost. The `Cow::Owned` clone of the
reconstruction is what lifts lassa's peak RSS from 469 M to 843 M; the lassa
`opt` run, which never builds a walker, peaks at 473 M. On mpox the peak is set
elsewhere and the clone does not show.

Screening accounts for about 660 ms of the 3.16 s by which a lassa round grew,
roughly a fifth. The rest is in the walk itself. One untested explanation: the
screening messages give internal nodes the *intersection* of their children's
missing ranges, so nodes carry less missing data than they do outside the walk,
which changes the group structure the walk then works over. That would make
screening responsible for the remainder as well, indirectly. Confirming it needs
the same counters on `9015dd2e0`, which this run did not build.

### Attachment group counting

`KeyedSiteTable::new` called `counted_groups`, which counted each spec's states
with `ProfileFrame::count_states` — block counts at the root, then a replay of
every change on the path from the root to the node, once per spec.

| dataset | tables | total | group counting | share of the table | specs | specs per table | share of CPU |
|---|---|---|---|---|---|---|---|
| ebola/362 | 24 303 | 4 267.5 ms | 1 597.9 ms | 37 % | 1 068 403 | 44 | 6.7 % |
| lassa/L/500 | 4 350 | 113 238.4 ms | 100 453.0 ms | **89 %** | 2 665 041 | **613** | **31.2 %** |
| mpox/2000 | 138 666 | 88 342.4 ms | 37 974.1 ms | 43 % | 13 964 051 | 101 | 8.5 % |

This answers the acceptance criterion of
[M-sparse-group-counts-are-replayed-from-the-root-once-per-spec](../issues/M-sparse-group-counts-are-replayed-from-the-root-once-per-spec.md),
which asked for a measurement of one regraft round before anything is changed.
**On lassa the remaining root replay is 31 % of all CPU in a regraft run**, and
it is 89 % of the cost of building an attachment table. The reason is visible in
the same row: lassa's walks build few tables but each one carries 613 specs,
against 44 on ebola and 101 on mpox, and each spec replays the path
independently. On ebola and mpox the replay is 7–9 % of CPU — real, but not the
first thing to fix.

## Recommendations at the time of the benchmark

1. **Share the replay across the specs of one table** (31 % of lassa regraft
   CPU). All 613 specs of a table walk the same root-to-node path. One walk that
   serves every spec is the single largest win measured here.
2. **Stop making a group for one site, or for none** (72 % of lassa's groups,
   ~46 % of ebola's and mpox's). On lassa the group representation currently
   earns 12 % over the explicit path it replaces; below some group size it earns
   nothing and should not be built.
3. **Keep the screening pass off the critical path** (6–7 % of wall, +80 % peak
   RSS on lassa). The guard it hides behind never fires, so it is not an
   exception path and should not be costed as one.
4. **Leave `FitchCounts::build` and the prepare cache alone.** Together they are
   under 1 % of CPU, and the cache's validation already costs about what it
   saves on lassa — there is nothing to recover.
