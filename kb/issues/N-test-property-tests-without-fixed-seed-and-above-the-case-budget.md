# Property tests without a fixed seed and above the case budget

The testing rules ask each property test for a fixed seed, at most about 100 cases, and no parsers in its runs. Most property tests of the workspace draw new random cases in every run, and some run far more than 100 cases. A failure then shows in one run and not in the next, and the cost of the large tests repeats in every test run.

## Counts

- 86 test files run `proptest!` blocks
- 41 of them set a `proptest_config`; 11 of these set `RngSeed::Fixed`:
  - `packages/treetime/src/build/__tests__/test_prop_mat_incremental_parsimony.rs`
  - `packages/treetime/src/ancestral/__tests__/test_prop_marginal_dense_sparse_simulated.rs`
  - `packages/treetime/src/ancestral/__tests__/test_marginal_root_invariance_prop.rs`
  - `packages/treetime/src/partition/__tests__/test_prop_resolve_rules.rs`
  - `packages/treetime/src/ancestral/__tests__/test_marginal_dense_sparse_prop.rs`
  - `packages/treetime/src/ancestral/__tests__/test_output_consistency_prop.rs`
  - `packages/treetime/src/gtr/__tests__/test_prop_model_document_roundtrip.rs`
  - `packages/treetime/src/partition/marginal/sparse/__tests__/test_group_profiles.rs`
  - `packages/treetime/src/build/__tests__/test_prop_samples_decode.rs#L31`: 200 cases
  - `packages/treetime/src/build/__tests__/test_prop_fitch_partition.rs#L25`: 200 cases
  - `packages/treetime/src/partition/marginal/sparse/__tests__/test_prop_path_states.rs#L9`: 200 cases
- The other 45 files use the proptest default, 256 cases and a random seed (`fn default_default_config()` in proptest 1.11.0, `src/test_runner/config.rs`)
- No `PROPTEST_RNG_SEED` or `PROPTEST_CASES` is set in `.config/`, `.cargo/`, or `justfile`. `dev/docker/run` only passes `PROPTEST_*` variables through to the container

## Configured above 100 cases, without a fixed seed

- `packages/treetime-utils/src/io/__tests__/test_prop_json_float_roundtrip.rs#L7`: 10,000 cases, each writes and parses JSON
- `packages/treetime/src/gtr/__tests__/test_prop_expanding_bracket.rs#L12`: 512 cases
- `packages/treetime/src/ancestral/__tests__/test_sparse_mutations_prop.rs#L15`: 300 cases
- `packages/treetime/src/gtr/__tests__/test_prop_gtr_q.rs#L15`, `test_prop_gtr_numerical.rs#L9`, `test_prop_gtr_expqt.rs#L10`, `test_prop_gtr_eigen.rs#L9`: 256 cases each
- `packages/util-newick/src/__tests__/test_prop_robust.rs#L12`: 256 cases

## Configured at or below 100 cases, without a fixed seed

The other 22 configured files, for example `packages/treetime/src/ancestral/__tests__/test_prop_ancestral_rate.rs#L9` (64 cases) and `packages/treetime/src/ancestral/__tests__/test_marginal_idempotency_prop.rs#L16` (50 cases). List them with `rg -l 'proptest_config' packages -g '*.rs'` and remove the files above.

## Fix direction

Give each property test a fixed seed and at most about 100 cases, and keep parsers out of its runs, as the testing rules require. Move a test whose purpose needs more cases into the slow test tier or replace it with example rows at its boundaries.

## Validation

`rg -l 'proptest!' packages dev -g '*.rs'` and `rg -l 'RngSeed::Fixed' packages dev -g '*.rs'` list the same files, and no `with_cases` or `cases:` value above 100 remains outside the slow test tier.
