# Fitch and sparse marginal comparison

The adapters measure three phases on a fixed tree and alignment with JC69 and terminal gap filling. Fitch includes attaching the sequences and building the Fitch partition. Sparse setup converts that result into a marginal partition. Marginal timing covers the backward and forward likelihood passes. Each process prints nanoseconds for those three phases and the resulting substitution log likelihood.

In a disposable copy of the current revision, append this line to `packages/treetime/src/test_utils/marginal.rs` if the adapter is absent.

```rust
include!(concat!(env!("CARGO_MANIFEST_DIR"), "/../../dev/bench/ancestral/current.rs"));
```

For September revision `826c3c5c4946afd0f67f7c1fd783cd73ffbfe4f7`, append `old.rs` to `packages/treetime/src/test_utils/marginal.rs` in a disposable source copy. Build both with `cargo test --locked --release -p treetime --lib --no-run`. Use the same compiler, release code generation profile and OpenBLAS library for both builds. The September library tests also require `--features clap`. The old checkout needs its pinned Git dependencies, C headers visible to bindgen and a linkable OpenBLAS installation.

Pass both executable paths to the runner. Each input directory must contain `opt_pars.nwk` and `aln.fa`. The runner uses one warmup per binary per dataset and alternates the order of the measured pairs.

```sh
python3 dev/bench/ancestral/compare.py --old /path/to/ancestral-old \
  --current /path/to/ancestral-current --output timings.tsv \
  .out/claude-night/{ebola_362,ncov_500,mpox_500,rsv_a_1000}
```
