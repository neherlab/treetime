# Ancestral SampleMode default: Argmax

v1 defaults `SampleMode` to `Argmax` (deterministic) rather than `Root` (stochastic sampling at root), as selected by v0 TreeTime via `sample_from_profile='root'`.

## v0 behavior

v0's `prof2seq()` in `packages/legacy/treetime/treetime/seq_utils.py` accepts `sample_from_prof` as a parameter. TreeTime sets `sample_from_profile='root'` in `packages/legacy/treetime/treetime/treetime.py#L214`, which samples from the posterior CDF at the root node and uses argmax everywhere else. The RNG is seeded from `--rng-seed` on the `TreeAnc` instance.

## v1 behavior

v1 defines `SampleMode` in `packages/treetime/src/partition/marginal/sample.rs` with variants `Argmax`, `Root`, `All`. The default is `Argmax`. The `ancestral` and `homoplasy` commands expose `--sample-from-profile=<argmax|root|all>` and pass the chosen mode and a generator seeded from `--seed` to `sample_sequences()` of the sparse and dense reconstructions. `Root` samples the posterior at the root only (argmax elsewhere), matching v0's `sample_from_profile='root'`; `All` samples at every internal node. In the sparse representation, a site where no descendant has data copies the state of the parent instead. Sampling applies only to marginal reconstruction; the forward-pass and convergence reads stay deterministic regardless of mode.

## Rationale

Deterministic default ensures reproducible output without requiring a seed parameter. A draw can select any state with positive posterior probability, even when the maximum is clear. Users who need root sampling can opt in via `--sample-from-profile=root --seed=N`. `Argmax` takes the state of `most_likely_state()` ([posterior-most-likely-state-tie-rule.md](posterior-most-likely-state-tie-rule.md)).

`Root`/`All` are reproducible within v1 under a fixed `--seed` (single-threaded preorder draw order, Xoshiro256++ generator of `get_random_number_generator()`), but are not byte-identical to v0: v0 draws from numpy's PCG64 while v1 uses Xoshiro256++. Without `--seed`, the run logs the seed it draws ([cli-seed-on-commands-with-random-steps.md](cli-seed-on-commands-with-random-steps.md)). The deterministic mode avoids differences from random draws, but v0 uses a strict argmax and v1 applies its tie tolerance.
