# Regraft optimize stops with "Unknown character: 'N'" on large mpox alignments

`treetime optimize --build-tree --tree-builder native-parsimony --no-indels --regraft-radius 2 --regraft-slack 1` stops with exit status 1 and

```
Error:
   0: When accessing alphabet index: Unknown character: 'N' (code 78)
```

during the second iteration of the optimize loop, right after the first regraft round and its polytomy resolution.

## Cause

`packages/treetime/src/partition/marginal/sparse/path_states.rs:129` breaks a tie between two states inherited into a parent's missing-data range by comparing `partition.alphabet.index(state)` of each. `Alphabet::index` (`packages/treetime/src/alphabet/alphabet.rs:226`) is defined only for the canonical states and returns an error for every other character, `N` included. The states that reach this comparison come from `for_each_state` over the range restored from the parent's `non_char` ranges, which can carry `N`, so the tie-break is given a character it cannot rank. The states that this function collects are reference labels for sites without data, where `N` is a legitimate label and not a canonical state.

## Evidence

- `data`: 10,000 mpox genomes aligned with Nextclade `3.30.0` against `nextstrain/mpox` (dataset tag `2026-07-07--14-07-11Z`), QC status `good` or `mediocre`, drawn at random with seed `20261218`
- binary: `implicit-node-seqs-clean` at `2da9d25ce`, release build, 8 threads
- `--seed 1` fails after 15:52, at iteration 2; run directory `.out/bench-large/runs/mpox/10000/tt_spr_s1/`
- `--seed 2` does not fail this way but exceeds the one-hour limit of the benchmark, so the frequency of the fault is not established
- not seen at 5,000 mpox sequences or below, nor on any SARS-CoV-2 size, in [kb/reports/2026-12-19-large-scale-tree-building-benchmark.md](../reports/2026-12-19-large-scale-tree-building-benchmark.md)

## Impact

The regraft workflow cannot finish on mpox alignments of this size, independently of the time limit. Long runs die partway with no tree.

## Fix direction

Rank the tie-break on a key defined for every character of the alphabet, for example the character code or an order that places the unknown character last, rather than on `Alphabet::index`. Decide first which label should win when a parent's missing range inherits `N` from one child and a definite state from another; the separation of Fitch references from inferred states is described in [kb/decisions/ancestral-marginal-sparse-parsimony-chain.md](../decisions/ancestral-marginal-sparse-parsimony-chain.md).
