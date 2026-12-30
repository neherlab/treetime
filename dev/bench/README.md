# Large-scale tree-building benchmark

These scripts time tree builders on large alignments and score the trees they build. The scripts use `.out/bench-large/` in the repository root.

Put GNU `time`, `timeout` and `pixi` on `PATH`. Only explicit `iqtree` validation jobs need `iqtree3`. Prepare the following paths under `.out/bench-large/`:

- `<dataset>/subsets/<N>.fasta`: input alignment
- `tools/treetime-2da9d25ce`, `tools/cmaple/build/cmaple` and `tools/cmaple32/build/cmaple`: benchmark binaries; the scorer also uses `tools/treetime-2da9d25ce`
- `tools/env/pixi.toml`: environment with Python and NumPy for the scorer

For initial tests, run `dev/bench/run_one.sh ncov 500 tt_spr 1` or the same
command with `mpox`. The `tt_spr` job uses the current `target/release/treetime`
with `--spr --no-indels`. The `tt_build` baseline still uses the pinned binary
with `--max-iter 0`. TreeTime runs with one thread. The default timeout for
each build and each timed likelihood evaluation is five minutes. Set
`TIMEOUT` in seconds to override it.

The driver requires Bash 5.1 or later. It runs up to six single-threaded
TreeTime builds concurrently on the eight-core benchmark machine. Use
`JOBS=1 dev/bench/driver.sh <jobs-file>` for isolated timings, or lower
`JOBS` for large inputs that may exhaust RAM. The five-minute limit starts
separately for each build. IQ-TREE and CMAPLE jobs run alone since each
requests eight threads. To repeat a job, use a new seed or move its previous
run directory. Record the concurrency limit when comparing timings.

1. Run `dev/bench/run_one.sh <dataset> <N> <tool> <seed>` for one timed build, or `dev/bench/driver.sh <jobs-file>` for a file with one space-separated job per line. Each build writes `runs/<dataset>/<N>/<tool>_s<seed>/`. Its last step writes `run.tsv`, the record of the attempt: a random attempt ID, the seed, the exit status, the time limit (`TIMEOUT`, default 300 s), the wall time in seconds, the peak resident memory in KiB and the SHA-256 of the tree. A failed or timed-out build is a recorded result. A directory without `run.tsv` holds no complete attempt.
2. Run `dev/bench/score_all.sh` or `dev/bench/score_one.sh <run-dir>` to score the tree of each successful attempt. The scorer writes `score/` in the run directory, with `score/score.tsv` as its last step. It refuses to replace an existing `score/`; move it to score again.
3. Run `python -I dev/bench/table.py` to print the tables. A score joins an attempt only when its attempt ID and alignment hash match and the tree is unchanged. The build records the hashes of the alignment, builder and tree. If the alignment has changed, rebuild before scoring.

`driver.sh` and `score_all.sh` continue after a failed job and exit 1 at the end when a job failed.

## Scores

- **Parsimony**: the Fitch score of `fitch.py`, with gaps and `N` as missing data and a polytomy scored as a star. Columns where all sequences allow one common state cost nothing on any tree and are left out. The tip names must match the alignment names exactly and one to one.
- **Log-likelihood**: the sequence log-likelihood of `treetime optimize --no-indels` on the fixed topology: collapse, sibling merging and reversion hoisting are off, the loop starts from branch lengths estimated from the data (`--initial-branch-lengths always`), and it runs to its convergence rule (a change below 0.1, at most 10 iterations). The score is the highest log-likelihood that the loop evaluated, at full precision from `--output-tracelog`; `optimize` restores the branch lengths and rates of that evaluation for its outputs. The scorer fails unless the tree that the run writes has the clades of the input tree.
- **Remaining dependence on the builder**: `optimize` infers its model from Fitch counts weighted by the input branch lengths, and the loop stops before the exact optimum, so the score still depends a little on the lengths that the builder emitted ([kb/issues/M-optimize-results-depend-on-input-branch-lengths-that-the-initial-guess-replaces.md](../../kb/issues/M-optimize-results-depend-on-input-branch-lengths-that-the-initial-guess-replaces.md)).
- **Record**: `score/score.tsv` holds the attempt ID, the SHA-256 of the tree, alignment and scoring binary, both scores, the number of tips, scored columns and loop evaluations, the time and memory of the scoring run, and its full command. `optimize` takes a seed only with `--build-tree`, so the scoring run has none; the seed of the build is in `run.tsv`.

## Prepare benchmark alignments

Run these commands in Bash from the repository root with Python 3, zstd, curl
and Nextclade 3.30.0. Use a fresh output directory for a new snapshot so that
old subsets cannot be confused with the new ones. The Nextstrain URLs change
over time. Keep the compressed inputs to reproduce a draw.

```bash
set -euo pipefail
b=.out/bench-large
mkdir -p "$b"/{mpox,ncov}/raw "$b/tools"
(
  cd "$b"
  base=https://data.nextstrain.org/files
  for f in metadata.tsv.zst aligned.fasta.zst; do
    curl -fL --retry 3 -D "ncov/raw/$f.headers" -o "ncov/raw/$f" "$base/ncov/open/$f"
  done
  for f in metadata.tsv.zst sequences.fasta.zst; do
    curl -fL --retry 3 -D "mpox/raw/$f.headers" -o "mpox/raw/$f" "$base/workflows/mpox/$f"
  done
  nextclade dataset get --name nextstrain/mpox --tag 2026-07-07--14-07-11Z --output-dir tools/mpox
  sha256sum {ncov,mpox}/raw/metadata.tsv.zst ncov/raw/aligned.fasta.zst \
    mpox/raw/sequences.fasta.zst tools/mpox/reference.fasta > inputs.sha256
  nextclade run -j 5 --in-order --input-dataset tools/mpox \
    --output-fasta mpox/raw/aligned.fasta.zst --output-tsv mpox/raw/nextclade.tsv \
    mpox/raw/sequences.fasta.zst
)
python3 dev/bench/subsample.py "$b/ncov/raw/aligned.fasta.zst" \
  "$b/ncov/raw/metadata.tsv.zst" "$b/ncov/subsets" --length 29903 \
  --sizes 500 1000 2000 5000 10000 20000 50000 100000 200000
python3 dev/bench/subsample.py "$b/mpox/raw/aligned.fasta.zst" \
  "$b/mpox/raw/nextclade.tsv" "$b/mpox/subsets" --length 197209 \
  --sizes 500 1000 2000 5000 10000 --all
```

The SARS-CoV-2 download is already aligned. Its FASTA headers match either
`strain` or `genbank_accession` in the metadata, which supplies `QC_overall_status`.
For mpox, Nextclade supplies the aligned sequences and `qc.overallStatus` by
`seqName`. Only `good` and `mediocre` records with A/C/G/T calls at 80% or more
of the reference sites qualify. Gaps and ambiguous bases do not count.
Conflicting or missing QC values exclude the corresponding ID.

The sampler streams the alignment and keeps the QC index and a uniform random
sample up to the largest size in memory. Use `--all` only for smaller pools.
It shuffles the sample and writes nested prefixes as `<N>.fasta` plus
`sample.tsv` with the original IDs, QC and called counts in sample order.
If a size exceeds the pool, it writes the actual pool size instead.
Reproduction requires the same input order, largest size or `--all` setting,
and seed (default `20261218`).
