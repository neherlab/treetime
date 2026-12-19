# Regraft optimize stops with "Listed and paired sites exceed the subtree group count" on large alignments

`treetime optimize --build-tree --tree-builder native-parsimony --no-indels --regraft-radius 2 --regraft-slack 1` stopped with exit status 1 on the benchmark build and

```
Error:
   0: Listed and paired sites exceed the subtree group count
```

after the regraft rounds finish, in the final branch-length phase. The optimisation itself had completed: the log shows the iteration limit reached, the indel-term phase entered, 418 zero-optimal internal edges collapsed, and iteration 13 printed, and only then the error. No tree is written, so a run of 17 minutes produces nothing.

## Cause

`checked_sub` at [packages/treetime/src/partition/marginal/sparse/edge_profiles.rs#L105](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs#L105) guards the pairing of fixed-state counts between an outside profile and a subtree profile: the count of a subtree group minus (`listed` + `paired`) underflows. The subtraction assumes that the sites listed for a group and the sites already paired through `taken` are disjoint subsets of that group's count. One of those assumptions fails on some trees; the companion guards at [edge_profiles.rs#L78](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs#L78) and [edge_profiles.rs#L112](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs#L112) cover the symmetric cases.

The guard at line 105 reports `<listed> listed and <paired> paired sites exceed the <count> sites of state <state> in subtree group <index>` in place of the message above.

## Reproducer

`data/lassa/L/200` (184 sequences, 8,619 sites, 55% of them variable) fails the same way in about 45 seconds, where SARS-CoV-2 needed 20,000 sequences and 17 minutes:

```
treetime optimize --build-tree --tree-builder native-parsimony --no-indels \
  --regraft-radius 8 --max-iter 30 --regraft-slack 1 --seed 1 -j 8 -a <aln>
```

Seeds 1, 3 and 0 fail; seed 2 completes. Without `--regraft-slack`, seed 3 fails and seeds 1 and 0 complete, so the candidate filter raises the rate but does not cause the fault. Diverse data reaches it far more readily than scale does: "at scale" in the title is a property of the low-divergence datasets it was first seen on, not of the bug. See [kb/reports/2026-12-19-lassa-tree-building-benchmark.md](../reports/2026-12-19-lassa-tree-building-benchmark.md).

## Evidence

- `data`: 20,000 SARS-CoV-2 genomes drawn at random from the good/mediocre-QC records of `https://data.nextstrain.org/files/ncov/open/` (2026-12-12), seed `20261218`
- binary: `implicit-node-seqs-clean` at `2da9d25ce`, release build, 8 threads
- `--seed 1` fails as above after 16:48; `--seed 2` on the same alignment completes in 19:00, so the failure depends on the tree and not on the alignment alone
- not seen at 10,000 sequences or below, on either the SARS-CoV-2 or the mpox dataset of the large-scale builder benchmark of 2026-12-19 (200,000 ncov and 13,112 mpox genomes, nested random prefixes down to 500 sequences)
- run directory: `.out/bench-large/runs/ncov/20000/tt_spr_s1/`

## Impact

A long run of the flagship workflow can end with no output, and the failure is silent until the very end. It is intermittent, so a retry with another seed may hide it rather than fix it.

## A small case with the same error

On `((t9:0.01,(t5:0.01,t11:0.01):0.01):0.01,t10:0.01);`, use t9 = ATAA, t5 = ANTA, t11 = A-AA and t10 = AAAA. Run `optimize` with `--keep-root --model jc69 --model-params mu=1 --no-indels --regraft-radius 2 --regraft-slack 1 --max-iter 2`. After one move and a collapse, the merged edge carried a deletion of A followed by an insertion of T. The group counts used A while the child carried T. Recording the net substitution gives a tree and keeps the count check intact. This explains the small case only. The input of the large run was unavailable.

## Checks on other small inputs

`fn test_prop_edge_profile_pairs_match_site_expansion()` in [packages/treetime/src/partition/marginal/sparse/__tests__/test_group_profiles.rs](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_group_profiles.rs) runs the marginal passes on trees that the native builder makes from alignments with gaps, `N` and ambiguity codes, once with the Fitch partition of the alignment and once with the one of the samples. On every edge it pairs the outside and subtree profiles site by site from the node states, and compares these pairs and their counts with those of `visit_edge_profiles()`. They agree in all 64 cases, and a fault that leaves the listed sites out of the subtree group count fails the test.

`listed` and `taken` count disjoint sites: `listed` counts sites that the outside message lists, `taken` counts the unlisted sites of the outside groups. The forward pass divides the posterior by the child's own group profile on every range where the child message has a group, also where the posterior folded that group, so each outside group lies inside one subtree group. The subtraction can then underflow only when the state counts of a subtree group and of the outside groups inside it disagree. Both count the node states that `PathStates` replays from the root sequence and the edge events, so a disagreement needs edge events or message labels that differ from those states. The marginal passes alone did not produce such a disagreement on these inputs, and the failing run had regrafted the tree before the final phase.

A separate check used 64 generated alignments of 4 to 12 samples and 8 to 32 columns, with seed `20261221`. It tried up to two non-home placements per eligible edge within radius 3, one move at a time. The grouped counts agreed with the individual site visits after each move. This check does not cover interacting moves in a batch or the original large tree.

## Fix direction

> [!IMPORTANT]
> **Investigation required.** Repeat the original run with the same input and seed. If the check fails, compare the per-site states, edge events and counts before and after each collapse at the first inconsistent edge. A different seed cannot settle this issue.
