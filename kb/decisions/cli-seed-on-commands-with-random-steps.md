# Seed handling: one seed per run, only on commands with a random step

v1 accepts `--seed` only on the commands that can draw random numbers: `timetree`, `ancestral`, `homoplasy`, `optimize`, and `build`. A run resolves one seed in the command layer and passes it to every random step. Without `--seed`, the command draws a seed and logs it whenever the run has a random step, so any run can be reproduced from its log.

## What v0 does

v0 adds `--rng-seed` to every analysis parser in `packages/legacy/treetime/treetime/argument_parser.py` (for example `mugration` at [L402](../../packages/legacy/treetime/treetime/argument_parser.py#L402) and `clock` at [L443](../../packages/legacy/treetime/treetime/argument_parser.py#L443)) and passes the value to the NumPy generator of each `TreeAnc` instance. Without a seed, the generator is seeded from entropy and the seed is not reported. v0 draws random numbers for polytomy resolution (`packages/legacy/treetime/treetime/treetime.py`), profile sampling (`prof2seq()` in `packages/legacy/treetime/treetime/seq_utils.py`), sequence simulation, random GTR models, and the Fitch root tie-break (`packages/legacy/treetime/treetime/treeanc.py`).

## What v1 does

- The random steps of v1 are the tree build (`build`, and `--build-tree` of `timetree`, `ancestral`, `homoplasy`, and `optimize`), profile sampling in `ancestral` and `homoplasy` (`--sample-from-profile=root|all`), and polytomy resolution in `timetree` (on by default, off with `--keep-polytomies`). `clock`, `mugration`, and `prune` have no random step and do not accept `--seed`. The Fitch root tie-break is deterministic ([ancestral-fitch-deterministic-root-state.md](ancestral-fitch-deterministic-root-state.md))
- `struct SeedArgs` in `packages/app-commands/src/commands/shared/seed.rs` owns the flag. `SeedArgs::resolve()` returns the given seed or draws one, and logs `<steps> is stochastic; seed <seed> (pass --seed to reproduce this run)` (`are` for several steps) when the run has a random step
- A seed is an integer from 0 to 2^53 - 1 (`9007199254740991`, `MAX_SEED` in `seed.rs`), the largest integer that a JavaScript number holds exactly: a larger seed would change silently in the web app (`9007199254740993` becomes `9007199254740992`). The `--seed` flag and the `seed` key of a config file reject a larger value with a message that names `seed`, and a drawn seed is uniform in this range. Seeds of TreeTime 0.x are NumPy seeds below 2^32, so no 0.x command line breaks
- The core takes a plain `u64` seed (`AncestralParams`, `AaParams`, `TimetreeParams`), and `get_random_number_generator()` in `packages/treetime-utils/src/sync/random.rs` takes a `u64`, so no core path reads entropy
- The generator is Xoshiro256++ (`rand::rngs::Xoshiro256PlusPlus`), seeded from the `u64` through SplitMix64
- In `ancestral`, the nucleotide and amino-acid reconstructions of one run share the resolved seed. Each reconstruction starts its own generator from that seed, so `--seed=N` reproduces both

## Rule for every random step

Every operation that draws random numbers (sampling, random tie-breaking, stochastic search, simulation) follows the same contract, in core code and in commands:

- Draw only from a generator that `get_random_number_generator(seed)` returns, or from one passed down from it; there is no other source of randomness
- Take the seed as a required `u64` parameter of the core function or its params struct. The core never draws a seed and never reads entropy
- Resolve the seed once per run in the command, with `SeedArgs::resolve()`: the `--seed` value when given, otherwise a random seed. The command logs the seed whenever the run has a random step, so an unseeded run can be reproduced with `--seed=<logged value>`
- Pass that one seed to every random step of the run. A step may start its own generator from the run seed, as the nucleotide and amino-acid reconstructions of `ancestral` do, so that each step stays reproducible on its own
- A command that gains its first random step gains `--seed` by flattening `SeedArgs` into its arguments, and names the step in its `SeedArgs::resolve()` call so that the log line appears
- Tests seed every generator with a fixed value

One v0 random step is not ported yet and must follow this rule when it is: root sampling in `timetree` ([kb/issues/M-timetree-root-sequence-not-sampled.md](../issues/M-timetree-root-sequence-not-sampled.md)).

## Rationale

- A seed that no random step reads gives the user a false promise of reproducibility
- Drawing one seed per run and logging it makes an unseeded stochastic run reproducible after the fact, which v0 does not offer
- The CLI reads the v0 spelling `--rng-seed` as `--seed` in the five commands that accept it, and drops it with its value in `clock` and `mugration`, where no random step reads a seed
- Xoshiro256++ fits scientific use: it passes the BigCrush and PractRand statistical test suites, its authors recommend it for simulation, and SplitMix64 seeding is the seeding they recommend ([Blackman and Vigna 2021](https://doi.org/10.1145/3460772)). It is fast, holds 32 bytes of state, can be copied, and gives the same numbers for a seed on every platform, WebAssembly included. `rand` ships it without a feature or an extra crate, and its output is fixed by the algorithm, so it does not change with `rand` releases the way `StdRng` may. A cryptographic generator such as ChaCha12 adds cost and gives unpredictability, which a scientific run does not need.

## Consequences

- Seeded runs are reproducible within v1, but not identical to v0, because v1 uses the Xoshiro256++ generator and v0 uses NumPy's PCG64 ([ancestral-sample-mode-default-argmax.md](ancestral-sample-mode-default-argmax.md), [timetree-stochastic-polytomy-resolution.md](timetree-stochastic-polytomy-resolution.md))
- Seeded results change when the generator or the sampling code of `rand` changes; a seed reproduces a run of the same TreeTime version
- Tests draw random numbers only through `get_random_number_generator()`; `clippy.toml` rejects `rand::rng`, `rand::make_rng`, `rand::rngs::StdRng`, `rand::rngs::SmallRng`, and `rand::rngs::SysRng`
