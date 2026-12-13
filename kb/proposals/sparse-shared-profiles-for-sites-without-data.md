# Can sparse sites share profiles without a tolerance?

**Today:** sparse mode groups sites by which children have data (`struct PartialGroups`). It also shares nearly equal profiles using [kb/decisions/sparse-fold-relative-tolerance.md](../decisions/sparse-fold-relative-tolerance.md). See [kb/algo/ancestral.md](../algo/ancestral.md) and [kb/reports/2026-12-13-sparse-partial-groups-missing-data.md](../reports/2026-12-13-sparse-partial-groups-missing-data.md).

**Proposal:** share identical inputs, including substitutions. In one exact run, 5.02 million posterior entries contained only 62,000 distinct state and profile pairs. The cost of finding those repeats is unknown.

> [!IMPORTANT]
> **Decision required.** Keep partial groups with a tolerance or use exact classes. First measure how many range boundaries the children contribute at each node, especially the 657-child root in the example below.

## Class-keyed shared profiles

A **profile** is a probability vector. A **class** identifies sites with the same state and the same ordered inputs. Record only the incoming messages that differ from their default, with each message's own class. Store one profile and count per state in each class. Map position ranges to classes.

- **Default:** no exceptions. An explicit site forms a class of one
- **Missing data:** a child with only gaps or `N` contributes no factor. A missing-data group records the pattern of children with default, missing or grouped input (`Fixed`, `Missing`, `Group(g)` in `segment_labels()` of `107ec665b`)
- **Substitutions:** include each differing child's class. Equal inputs in the same order give equal profiles. Include the rate for site-specific rates; unique rates prevent sharing
- **Computation:** `combine_messages()` and `compute_msg_to_child()` merge input range boundaries and evaluate each class once. Counts weight log-likelihoods and branch objectives. [sparse.rs](../../packages/treetime/src/partition/optimize/sparse.rs) already groups equal coefficients in `GroupedSiteContributions`

With the same arithmetic per profile, only the summation order changes. The 62,000 posterior and 636,000 outside profiles below are potential targets. Different input classes can give the same result, so counts of distinct outputs alone cannot establish the cost.

## Exact posteriors below the root

The earlier forward pass shared a posterior above $1-10^{-4}$ even when the backward pass kept a missing child or a substitution explicit. The root required bitwise equality. The unmerged `7b4e0ba78` (`fix/sparse-posterior-below-root`) required it below the root too, preserving explicit backward entries in the forward product. Sparse and dense agreed within 2e-12 on the root-polytomy tests.

Production mpox B.1 build: 4,946 tips, 197,209 sites, 657 root children. Counts cover one forward pass. Each explicit site can recur in the node posterior and every child's outside message.

| Quantity | Approximate fold | Exact rule |
|---|---:|---:|
| `timetree` wall time, one thread | 270 s | 552 s |
| Explicit posterior entries, summed over nodes | 15.3k | 5.02M |
| Explicit outside-message entries, summed over edges | 5.05M | 33.0M |
| Bit-distinct (state, profile) posterior entries, summed over nodes | | 62k |
| Bit-distinct (state, profile) outside entries, summed over edges | | 636k |

- **Repetition:** about 4.4k entries differed from the shared profile by at least 1e-9 and 3.06M by less than 1e-16. Matching states and patterns of disagreeing children explain the repeated inputs
- **Accuracy:** the threshold changed a long-branch polytomy edge objective by up to 0.043 nats. In the production run, exact comparison raised `log_lh_seq` by 26.6 nats and moved 1,147 of 6,396 dates, 16 by 1 to 3 days. The root moved 2.54 days, outside the threshold run's 90% interval
- **Units:** a difference of $d$ nats means a likelihood ratio $e^d$. One nat gives 2.72; one bit is $\ln 2\approx0.69$ nats. The usual one-parameter likelihood-ratio approximation uses a drop of 1.92 nats for a 95% interval

<details><summary>Root comparison: 12, 50 and 150 children</summary>

With 12 children, branch lengths 0.01 and `N` runs in all but one tip, the root retained 58 of 60 sites. Its branches had 114 coefficient entries versus 67 below the root. With 50 children, identical coefficient bits allowed merging. With 150, profiles underflowed and folded.

A relative-fold comparison found 6 or 7 entries per child at the root versus 5 below it. See [kb/issues/N-sparse-root-polytomy-keeps-more-contribution-entries.md](../issues/N-sparse-root-polytomy-keeps-more-contribution-entries.md) for a separate count. Exact classes would apply one rule at both positions.

</details>

## Trade-offs

| Representation | Benefit | Cost or limit |
|---|---|---|
| Partial groups | Near the time and memory of the original, incorrect implementation | Every reader handles a third storage kind |
| Separate entries | Simplest code | Long missing runs cost seconds and up to four times the memory in the comparisons below |
| Bitwise comparison with separate entries | Matches dense in the polytomy tests | More than twice the run time above |
| Exact classes | Could remove repeated work for missing data and substitutions | Range handling in every reader, likely at least as much code as `107ec665b` |
| One copy of missing ranges per node | Could keep a single entry type | Requires closed forms by state and range length for the forward pass and objective. Untested |

## Measurements

<details><summary>How the original partial groups worked</summary>

Before grouping, [backward.rs](../../packages/treetime/src/partition/marginal/sparse/backward.rs) (`combine_child_messages`) stored each missing child site separately above its subtree, except where the node itself had a gap or unknown. [forward.rs](../../packages/treetime/src/partition/marginal/sparse/forward.rs) (`compute_msg_to_child`) removed these sites individually from outside counts. [SparseEdgeBackward](../../packages/treetime/src/partition/storage/sparse.rs) carried the ranges in `child_no_data`. Work grew with the sum of missing lengths over nodes.

`107ec665b` (`perf(sparse): group sites without data below a child into shared profiles`) added groups (`site_groups.rs` and `site_grouping.rs`, about 260 lines; about 600 total including readers). `2a41a522e` removed that implementation.

- **Storage:** `SparseSeqDistribution` used `variable` for explicit sites and `fixed` for counts by state where children agree. Partial groups added ranges, group IDs and counts by Fitch state. Readers checked explicit sites first, then groups, then defaults
- **Construction:** group equal input patterns across ranges. Leave all-default ranges in `fixed`. Exclude explicit candidates, count states and weight each product by its count. Per-site rates disabled grouping
- **Readers:** edge propagation, outside messages, branch objectives, sequences, mutations and ambiguity codes

</details>

<details><summary>Time, memory and output differences with and without grouping</summary>

`treetime optimize --representation=sparse --tree=<dataset>/tree.nwk --alignment=<dataset>/aln.fasta.xz --output-all=<dir>`, otherwise defaults. Release builds (`just build-release treetime`): `a973a2f45` on `rust` (incorrect at missing child sites), `39a938bcb` (grouped), `2a41a522e` (ungrouped).

Linux, 20 hardware threads, load 1.5 to 5. `/usr/bin/time -f "%e %U %S %M"` measured elapsed time, CPU time (user plus system) and peak resident memory. Medians of three alternating runs per binary on `sc2/2844` and `mpox/clade-ii/500`, one run each elsewhere.

| Dataset | Before the fix | With grouping | Without grouping |
|---|---|---|---|
| `dengue/2000` | 0.75 s, 5.33 s CPU, 200 MB | 1.19 s, 8.53 s CPU, 215 MB | 1.44 s, 11.89 s CPU, 281 MB |
| `sc2/2844` | 1.14 s, 3.45 s CPU, 220 MB | 1.66 s, 6.81 s CPU, 260 MB | 4.01 s, 27.93 s CPU, 568 MB |
| `sc2/5100` | 3.03 s, 8.30 s CPU, 469 MB | 5.79 s, 20.38 s CPU, 490 MB | 12.46 s, 118.30 s CPU, 1590 MB |
| `mpox/clade-ii/500` | 0.59 s, 2.47 s CPU, 227 MB | 0.93 s, 5.73 s CPU, 240 MB | 5.46 s, 60.48 s CPU, 964 MB |
| `mpox/clade-ii/2000` | 2.96 s, 12.51 s CPU, 863 MB | 4.20 s, 25.27 s CPU, 915 MB | 21.68 s, 287.79 s CPU, 3277 MB |

CPU time measures total work. With four threads the ungrouped `mpox/clade-ii/2000` run exceeded a minute.

Grouping multiplies one log contribution by its count instead of summing identical terms. Rounding can move an optimizer's stopping point. Both designs matched dense within 1e-10 in missing-data tests.

| Run | Result |
|---|---|
| `optimize` on `flu/h3n2/500` | identical files |
| `ancestral --method-anc=marginal --representation=sparse --impute-missing-data` on `mpox/clade-ii/500` | identical files |
| `prune --collapse-short=1e-6 --collapse-empty` on `mpox/clade-ii/500` | identical files |
| `optimize` on `sc2/2844` | same tree; 1371 branch lengths differ, by at most 2.8e-9 relative |
| `optimize` on `mpox/clade-ii/500` | same tree; 417 branch lengths differ, by at most 1.6e-9 relative |
| `optimize --no-indels` on `mpox/clade-ii/500` | same tree; 299 branch lengths differ, by at most 2.6e-6 relative |

</details>

<details><summary>Earlier measurements under higher load</summary>

Same host, load 13 to 60, default representation, five alternating runs per intermediate binary. The ncov input came from the Nextstrain workflow, outside `data/`, with `--model infer --no-indels`. Empty cells have no measurement.

| Measurement | Before the fix | Without grouping | With grouping |
|---|---|---|---|
| `sc2/2844` wall time | 0.65 s to 0.74 s | 2.39 s | 0.87 s |
| `sc2/2844` CPU time | 2.12 s | | 3.45 s |
| `sc2/2844` peak memory | 216 MB to 225 MB | 595 MB | 255 MB to 264 MB |
| `sc2/2844` time per `optimize` iteration | 20 ms | 300 ms | |
| ncov wall time | 2.00 s to 2.06 s | 3.71 s | 2.16 s |
| ncov CPU time | 5.50 s | | 7.21 s |

</details>

## Related techniques

<details><summary>Site repeats, genome lists and outside messages</summary>

- **Site repeats** (Kobert, Stamatakis, Flouri 2017, [doi:10.1093/sysbio/syw075](https://doi.org/10.1093/sysbio/syw075)). Each directed partial likelihood assigns class IDs per site. For two children, `corax_update_repeats()` in `.repos/coraxlib/src/corax/core/repeats.c` indexes the pair by `site_id_left[s] + site_id_right[s] * ids_left` and computes each class once. `corax_default_enable_repeats()` disables repeats when child classes exceed half the site count. RAxML-NG enables repeats by default (`opts.use_repeats = true` in `.repos/raxml-ng/src/CommandLineParser.cpp`), except for probabilistic alignments and tip-inner optimization
- **CMAPLE** (`.repos/cmaple`). Genome lists store reference, nucleotide, `N` or explicit-vector regions. In `alignment/seqregions.cpp`, `merge_N_RACGT_TwoLowers()` passes the other child through exactly. Three approximations prevent exact sharing: `merge_identicalRACGT_TwoLowers()` uses a log term linear in length, `SeqRegions::simplifyO()` selects a sole state above `threshold_prob` (default 1e-8 in `utils/tools.cpp`), and region comparisons use tolerances
- **Outside message:** the parent-state distribution given evidence outside a child's subtree. v1 divides the parent posterior by the child's message. v0 does this in log space (`node.marginal_outgroup_LH` in `packages/legacy/treetime/treetime/treeanc.py`). With positive factors, division avoids subtractive cancellation. `fix_branch_length()` bounds lengths and `divide_out_value()` guards underflow. Prefix and suffix products avoid division but still need every sibling. Different multiplication orders can prevent bitwise sharing. Division gives agreeing children identical results for identical inputs

</details>
