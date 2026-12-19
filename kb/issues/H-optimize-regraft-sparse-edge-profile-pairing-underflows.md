# Regraft optimize stops with "Listed and paired sites exceed the subtree group count" on large alignments

`treetime optimize --build-tree --tree-builder native-parsimony --no-indels --regraft-radius 2 --regraft-slack 1` stops with exit status 1 and

```
Error:
   0: Listed and paired sites exceed the subtree group count
```

after the regraft rounds finish, in the final branch-length phase. The optimisation itself had completed: the log shows the iteration limit reached, the indel-term phase entered, 418 zero-optimal internal edges collapsed, and iteration 13 printed, and only then the error. No tree is written, so a run of 17 minutes produces nothing.

## Cause

`checked_sub` in `packages/treetime/src/partition/marginal/sparse/edge_profiles.rs:107` guards the pairing of fixed-state counts between an outside profile and a subtree profile: the count of a subtree group minus (`listed` + `paired`) underflows. The subtraction assumes that the sites listed for a group and the sites already paired through `taken` are disjoint subsets of that group's count. One of those assumptions fails on some trees; the companion guards at lines 83 and 110 cover the symmetric cases.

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
- not seen at 10,000 sequences or below, on either dataset of [kb/reports/2026-12-19-large-scale-tree-building-benchmark.md](../reports/2026-12-19-large-scale-tree-building-benchmark.md)
- run directory: `.out/bench-large/runs/ncov/20000/tt_spr_s1/`

## Impact

A long run of the flagship workflow can end with no output, and the failure is silent until the very end. It is intermittent, so a retry with another seed may hide it rather than fix it.

## Fix direction

Reduce the failing case: keep the regrafted topology of the seed-1 run (`built.nwk` plus the regraft log) and re-enter the final phase on it, then find the group whose `listed` and `paired` overlap. Check whether `listed_by` can count a site that `taken` has already counted when a subtree group's ranges overlap two outside groups.
