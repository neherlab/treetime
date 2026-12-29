# SPR rounds inside `optimize`

> Proposal, 2026-12-29, revised after review the same day. Follows [spr-move-selection.md](spr-move-selection.md), whose rounds are built and measured, test-only, in `rounds.rs` ([2026-12-29-spr-rounds.md](../reports/2026-12-29-spr-rounds.md)). Nothing here is built.

## What the measurements settle

From branch-length-optimised parsimony trees, rounds alternating with branch-length fits reach −37021.93 on ebola and −248818.63 on rsv, both under `--no-indels`. Both pass IQ-TREE's tree, by 1.6 and 2.3 log units. A round costs about 3 s on ebola and 16 s on rsv on one thread; applying a batch and the pass cost under 1 s. The settings that work:

- radius 10, slack 0, shortlist 3, `min_gain` 1e-3, margin 0, tolerance 1e-3;
- loose fits, attaching at nodes by the pendant.

Compatible moves were additive; every batch realised its prediction. Branch-length fits between cycles add 0.004–0.34.

## One objective: the sequence likelihood

The refinement uses the sequence likelihood throughout: scoring candidates, fitting their lengths, acceptance, fallback, and the branch-length fits between cycles. The requested indel policy comes back for the final phase only.

Indels are a different criterion, and mixing them in now would make the rounds hard to reason about:

- **Inconsistent objectives.** Candidates are ranked and fitted on sequences. Judging acceptance on sequences plus indels would let a move with sequence gain 5 and indel loss 8 block a compatible move gaining 3 + 1, and the halving criterion would compare a combined gain against a sequence-only best.
- **Zero lengths.** The node shortcut gives some arms zero length; an edge with an indel and zero length has an indel log-likelihood of −∞ (`indel.rs`), before any fit under the combined objective.
- **Evidence.** On SC2, the removed implementation saw a sequence gain of 146 come with an indel loss of 145: missing sequence written as gaps groups incomplete sequences. The measurements here were all under `--no-indels`.

Indels can come later: first in the branch-length fit, perhaps in a later stage for topology, with scoring and acceptance on the same objective.

## Control flow

`run_optimize_loop` calls `final_phase` directly today, and `final_phase` calls `iterate`. With SPR off, nothing changes. With SPR on:

```
run_optimize_loop
├── initialisation
├── if SPR is on: refinement, sequence likelihood only, topology ops off
│   ├── length and rate optimisation (the existing iterations)
│   └── cycles, at most --spr-max-cycles
│       ├── settle: a consistent state to search from (below)
│       ├── rounds until one accepts nothing, at most a cap per cycle
│       ├── stop if the cycle accepted nothing
│       └── length and rate optimisation
├── existing final_phase, with the requested indel policy and topology operations
├── restore the best iteration
└── existing final cleanup
```

The final phase is unchanged, including its topology operations over successive iterations. While SPR runs they stay off: collapsing zero-length edges in between made the removed implementation alternate between two trees.

The [staged folding experiment](spr-staged-folding.md) proposes a cheaper first cycle followed by a full search at standard tolerance.

## A consistent state for every search

Every search starts from a topology, lengths, rates, messages and a log-likelihood that agree. A phase helper, `settle`, guarantees that, rather than relying on callers to reproduce the logic at the end of `final_phase`:

1. **Restore the best evaluated lengths and rates of the current topology.** `iterate` can stop at `max_iter` right after changing lengths, before evaluating them. `restore_best` can change lengths and partition rates.
2. **Run a pass** on the restored state. Its messages and log-likelihood are the ones the search uses.

After a round accepts a batch:

- the new topology, lengths and messages come from the round's own pass on the accepted copy;
- `state.indels` is recounted on the new graph, for the final phase;
- the convergence history starts afresh, and **the accepted configuration counts as a valid starting point.** This differs from `topology_changed_after_fit`, which excludes the next evaluation from being best because other topology operations leave provisional lengths. SPR supplies fitted attachment lengths and has evaluated the tree, so later length fits may fall back to it.

`TopologyHistory` gets an entry point for that: reset, and record the accepted configuration as the current best.

## Partition rates

Resolving parsimony ties by differences in rates between partitions is one reason for SPR, so rates need a defined place:

- partition rates are estimated before the first round, when enabled;
- models and rates stay fixed during each cycle's rounds;
- between cycles, the existing machinery updates rates and lengths as the user's settings ask;
- a change of rates invalidates the previous cycle's messages and scores. The next cycle's `settle` pass rebuilds them.

## Unsupported configurations and limits

- **Sparse only.** `--spr` with the dense representation is an error, not a silent no-op.
- **One topology.** The placement walk needs every partition to share the tree. Graphs whose partitions inherit along different parents, the segment inheritance patterns that `series_groups` handles, are an error with `--spr`.
- **Iteration limits.** `--spr` with `max_iter` 0 skips the refinement, with a warning. Cycles are capped by `--spr-max-cycles` and rounds per cycle by a fixed cap, independently of `max_iter`. The length optimisation between cycles uses the existing iterations and their `dp` criterion.

## Flags

Opt-in at first: `--spr`, off by default, with `--spr-min-gain` (1e-3), `--spr-radius` (10) and `--spr-max-cycles`. It becomes the default once more datasets are measured.

## Names

A move adds one internal node and removes one. New internal nodes stay unnamed, as resolved polytomies are today, and the output names them as it names other unnamed nodes. To check: the merge ledger and anything else keyed by node.

## Moving the code out of tests

- `placement.rs`, `regraft.rs` and `rounds.rs` lose `#[cfg(test)]`. What only tests use moves to the tests, or stays behind `#[cfg(test)]`: `Placements::scores`, `fitted_stay`, the zero-arm audit, the fit-lift helpers, the halving test realiser.
- The library lint rules apply: no `unwrap` or `expect`, no silent `as`, no `std` hash maps, no integer division.
- Timings in `Round` stay as debug output.

## Tests

- **End to end:** `optimize --spr` on a small simulated tree, from a perturbed topology, never loses sequence likelihood across the refinement, and reaches at least the true tree's log-likelihood.
- **Partitions with different rates:** several partitions with very different rates, including a case where a change of topology improves the likelihood without changing the total parsimony score.
- **Consistent state:** the log-likelihood each search starts from equals a fresh pass on the settled state; after an accepted batch, the next length fit may keep the accepted configuration.
- **Indels kept out:** with indels in the data and the default policy, the refinement's trace rows are sequence-only, and the final phase's rows carry the requested objective.
- **Errors:** dense partitions, and partitions with different inheritance, refuse `--spr`; `max_iter` 0 warns and skips.
- **Unchanged without `--spr`:** the existing optimize tests pass unchanged.
- **Data:** ebola and rsv through the CLI, against the test-driven schedule: −37021.9 and −248818.6 under `--no-indels`.

## Order of work

1. Move the three modules into production, test-only parts kept apart; clippy clean. No behaviour change.
2. The refinement in `run_optimize_loop` behind `--spr`: `settle`, cycles, the history entry point, sequence-only objective, errors and limits; the tests above; ebola and rsv through the CLI.
3. Parallel search across subtrees on rayon; timing. The search is independent per subtree on shared messages, and about 70 % of a round.
