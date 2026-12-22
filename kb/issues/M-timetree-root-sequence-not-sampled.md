# `timetree` takes the most likely root sequence where v0 samples it

v0 `timetree` samples the root sequence from its posterior in the maximum-likelihood reconstructions that receive `sample_from_profile='root'`. v1 `timetree` always takes the most likely state at the root. No decision records this difference, so it is an unapproved v0 divergence until the team decides.

## What v0 does

`TreeTime._run()` passes `sample_from_profile='root'` to the sequence calls of the run: the first one, the one after rerooting, the ones after polytomy resolution, and the one in every iteration ([packages/legacy/treetime/treetime/treetime.py#L211-L217](../../packages/legacy/treetime/treetime/treetime.py#L211-L217), [packages/legacy/treetime/treetime/treetime.py#L345-L348](../../packages/legacy/treetime/treetime/treetime.py#L345-L348)). The value is hardcoded and no command-line flag changes it. Both maximum-likelihood reconstruction methods sample at the root and take the most likely state at all other nodes:

- Marginal: `_ml_anc_marginal()` ([packages/legacy/treetime/treetime/treeanc.py#L785-L792](../../packages/legacy/treetime/treetime/treeanc.py#L785-L792))
- Joint: `_ml_anc_joint()` ([packages/legacy/treetime/treetime/treeanc.py#L1023-L1033](../../packages/legacy/treetime/treetime/treeanc.py#L1023-L1033))

`prof2seq()` draws one uniform number per profile row (one per pattern with sequence compression) from the generator seeded by `--rng-seed` and picks the state by inverse CDF ([packages/legacy/treetime/treetime/seq_utils.py#L266-L271](../../packages/legacy/treetime/treetime/seq_utils.py#L266-L271)). Without `--rng-seed`, the seed comes from entropy and is not reported. Augur `refine` runs through the same `TreeTime.run()` with root sampling.

## What v1 does

v1 `timetree` writes the sequences and mutations of the marginal reconstruction with the most likely state at every node (`fn final_partition_results()` [packages/treetime/src/timetree/pipeline.rs#L784](../../packages/treetime/src/timetree/pipeline.rs#L784) calls `fn stream_alignment_sequences()` [packages/treetime/src/partition/alignment_sequences.rs#L22](../../packages/treetime/src/partition/alignment_sequences.rs#L22), which reaches `fn stream_sequences()` of `enum ReconstructionRef` [packages/treetime/src/partition/marginal/reconstruction.rs#L251](../../packages/treetime/src/partition/marginal/reconstruction.rs#L251)). Sampling from the posterior exists only in the `ancestral` command (`--sample-from-profile`). [kb/decisions/ancestral-sample-mode-default-argmax.md](../decisions/ancestral-sample-mode-default-argmax.md) approves the most-likely-state default for `ancestral` only.

## Impact

- At columns where the root posterior has no dominant state, v1 and v0 can write a different root state, and therefore different mutations on the branches below the root, in the reconstructed sequences, augur node-data JSON, Auspice JSON, and UShER MAT outputs
- v0 output at those columns changes with the seed; v1 selects the same state for a given posterior
- In v0 `joint` branch-length mode, the sampled root also changes the branch lengths below the root, and with them the node dates

## Potential solutions

- Approve the most likely root state for `timetree` as an intentional change, and extend the decision to cover it
- Match v0: sample the root in every `timetree` reconstruction. This adds a random step to every `timetree` run, so it must follow [kb/decisions/cli-seed-on-commands-with-random-steps.md](../decisions/cli-seed-on-commands-with-random-steps.md): draw from `get_random_number_generator()` with the run seed that `SeedArgs::resolve()` returns (the `--seed` value, or a drawn seed that the run logs). The caller in `packages/app-commands/src/commands/timetree/run.rs#L68-L75` must then include root sampling in the random steps whenever an alignment is present
- Expose the root sampling as an option of `timetree`, with the most likely state as the default

## Related issues

- v0 `clock` calls `TreeTime.run()` with an alignment when `--covariation` is set and `--keep-root` is absent (`packages/legacy/treetime/treetime/wrappers.py#L978-L981`); v1 `clock` reads no alignment

> [!IMPORTANT]
> **Decision required.** The team must choose one of the potential solutions above: approve the most likely root state for `timetree`, match v0 by sampling the root, or add an option with the most likely state as the default.

## Proposed implementation plan

- **Approve the most likely root state**: extend [kb/decisions/ancestral-sample-mode-default-argmax.md](../decisions/ancestral-sample-mode-default-argmax.md) to cover `timetree`, with user approval; no code change
- **Sample the root (default or option)**:
  1. Reuse `SampleMode::Root` from `packages/treetime/src/partition/marginal/sample.rs` through `fn sample_sequences()` in `packages/treetime/src/partition/marginal/reconstruction.rs`
  2. Pass the generator from `get_random_number_generator()` with the seed of `SeedArgs::resolve()` into every reconstruction of the `timetree` run, and include root sampling in the list passed to `SeedArgs::resolve()` as a random step when an alignment is present
  3. For the option variant, add the flag to the `timetree` arguments and run `just gen` for the schemas
  4. Tests: a unit test on a two-leaf tree with an analytical root posterior (product of the two branch propagators and the root frequencies) that checks the frequency of each sampled root state over many seeds against the posterior with a binomial bound; a test that two runs with the same `--seed` write the same sequences
  5. Validate against v0 with `--rng-seed` only by distribution: the share of runs per root state at a column with no dominant state, because the generators differ
