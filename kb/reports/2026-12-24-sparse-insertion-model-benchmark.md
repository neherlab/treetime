# Sparse backend after the insertion model: reference-tree benchmark

Measures the sparse marginal backend at `5a4bec45f` against `9015dd2e0`, the
commit before [insertions started independent substitution
histories](../proposals/insertion-substitution-origins.md), on the reference
trees of ebola/362, mpox/clade-ii/2000 and lassa/L/500, running branch-length
optimization.

## Protocol

Machine: 8 cores, 30.5 GB, otherwise idle, one job at a time. Both binaries are
release builds with the repository's own flags, built from the same target
directory.

```
treetime optimize --config <dataset>/optimize.yaml --representation sparse \
  -j 8 --verbosity debug --output-all <dir>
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

| dataset | base min | head min | Δ | base med | head med | base RSS | head RSS | Δ |
|---|---|---|---|---|---|---|---|---|
| ebola/362 | 0.50 s | 0.43 s | **−14 %** | 0.56 | 0.51 | 73 M | 69 M | −5 % |
| lassa/L/500 | 13.42 s | 7.17 s | **−47 %** | 14.67 | 7.52 | 463 M | 473 M | +2 % |
| mpox/2000 | 26.95 s | 21.95 s | **−19 %** | 27.58 | 22.52 | 816 M | 816 M | 0 % |

| dataset | arm | branch-length iterations | median iteration |
|---|---|---|---|
| ebola/362 | base | 7 | 0.05 s |
| ebola/362 | head | 7 | 0.03 s (−40 %) |
| lassa/L/500 | base | 9 | 2.33 s |
| lassa/L/500 | head | 12 | 0.89 s (−62 %) |
| mpox/2000 | base | 18 | 0.94 s |
| mpox/2000 | head | 18 | 0.59 s (−37 %) |

## Outputs

| dataset | topology identical | tree length base → head |
|---|---|---|
| ebola/362 | yes | 0.05410 → 0.05411 (+0.0 %) |
| lassa/L/500 | yes | 12.0278 → 11.9293 (−0.8 %) |
| mpox/2000 | yes | 0.02906 → 0.02883 (−0.8 %) |

Branch lengths move by under a percent in total, in the expected direction: an
insertion no longer inherits a profile across its origin, so the branch that
carries it no longer pays for a transition it never made. Log-likelihoods are
not comparable across the arms, because the model changed.

## Instrumentation

CPU shares, with the run's total CPU seconds as the denominator.

| dataset | CPU | prepare waste | `FitchCounts::build` | group loop | explicit loop |
|---|---|---|---|---|---|
| ebola/362 | 1.5 s | 0.7 % | 0.5 % | 13.1 % | 3.2 % |
| lassa/L/500 | 43.1 s | 0.9 % | 0.3 % | 7.3 % | 16.5 % |
| mpox/2000 | 75.5 s | 0.1 % | 0.3 % | 19.2 % | 0.6 % |

### `ProfilePath::new` on cache hits

`FitchCounts::prepare` builds a fresh `ProfilePath` and compares it against the
cached one before it can decide to reuse the cache. On a hit that build is
thrown away. The comparison itself is free; the path build is the whole cost.

| dataset | prepares | hits | validation | of it, thrown away | comparison |
|---|---|---|---|---|---|
| ebola/362 | 7 | 5 | 16.3 ms | 11.1 ms | 0.6 ms |
| lassa/L/500 | 9 | 7 | 512.9 ms | 385.3 ms | 4.9 ms |
| mpox/2000 | 10 | 4 | 162.9 ms | 65.5 ms | 2.1 ms |

Against the builds those hits avoid, at the run's own mean build cost:

| dataset | spent on hits | build avoided | net |
|---|---|---|---|
| ebola/362 | 11.1 ms | 5 × 3.6 = 18.3 ms | +7 ms |
| lassa/L/500 | 385.3 ms | 7 × 60.6 = 424 ms | **+39 ms (0.1 % of CPU)** |
| mpox/2000 | 65.5 ms | 4 × 42.9 = 172 ms | +106 ms |

So the cache is not worth eliminating, but on lassa it is barely worth having:
validating costs within 3 % of what it saves. It pays on mpox because a build
there is cheap relative to a path. A cheaper validation — a generation counter
on the partition, say — would turn a wash into a saving, but the amount at stake
is a tenth of a percent, so this is not where to spend effort.

### `FitchCounts::build`

| dataset | builds | total | per build | nodes | tree rows |
|---|---|---|---|---|---|
| ebola/362 | 2 | 7.3 ms | 3.6 ms | 1 259 | 36 160 |
| lassa/L/500 | 2 | 121.2 ms | 60.6 ms | 1 649 | 966 583 |
| mpox/2000 | 6 | 257.4 ms | 42.9 ms | 19 954 | 1 122 606 |

Rebuilding the index is 0.1–0.5 % of CPU everywhere. The persistent segment tree
does its job: lassa builds 587 rows per node, mpox 48, and a build stays near
50 ms across a 10× difference in node count. **This is not a cost worth
attacking.**

### Partial group sizes

| dataset | groups | empty | singleton | reference sites | mean per group | kept | explicit sites |
|---|---|---|---|---|---|---|---|
| ebola/362 | 93 355 | 0.8 % | **55.7 %** | 3 330 660 | 35.7 | 40 301 | 108 564 |
| lassa/L/500 | 1 360 941 | **28.9 %** | **43.4 %** | 7 346 713 | **5.4** | 783 178 | 14 973 934 |
| mpox/2000 | 6 059 216 | 0.0 % | 46.1 % | 445 464 708 | 73.5 | 2 489 655 | 865 825 |

Between 43 % and 56 % of partial groups carry a single reference site. Each one
still computes, normalizes and compares a profile for every canonical state —
four profiles to cover one site, where an explicit site computes one. This is
[M-sparse-single-missing-sites-get-a-partial-group-instead-of-an-explicit-site](../issues/M-sparse-single-missing-sites-get-a-partial-group-instead-of-an-explicit-site.md),
measured.

Lassa adds a second case: **29 % of its groups carry no reference site at all**.
They exist because the coverage pattern changes there, and they still pay four
profiles for zero sites. Together, 72 % of lassa's groups cover one site or
none.

### Explicit versus grouped profile calculations

Throughput per reference site:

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

## What the numbers say to do next

1. **Stop making a group for one site, or for none** (72 % of lassa's groups,
   ~46 % of mpox's and more of ebola's). On lassa the group representation
   currently earns 12 % over the explicit path it replaces; below some group size
   it earns nothing and should not be built.
2. **Leave `FitchCounts::build` and the prepare cache alone.** Together they are
   under 1 % of CPU, and the cache's validation already costs about what it
   saves on lassa — there is nothing to recover.
