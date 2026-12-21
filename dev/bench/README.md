# Large-scale tree-building benchmark

These scripts time tree builders on large alignments and score the trees they build. Earlier versions produced the tables in [kb/reports/2026-12-19-large-scale-tree-building-benchmark.md](../../kb/reports/2026-12-19-large-scale-tree-building-benchmark.md); that report lists how its scoring differs from the scoring here. The scripts use `.out/bench-large/` in the repository root.

Put GNU `time`, `timeout`, `pixi` and `iqtree3` on `PATH`. Prepare the following paths under `.out/bench-large/`:

- `<dataset>/subsets/<N>.fasta`: input alignment
- `tools/treetime-2da9d25ce`, `tools/cmaple/build/cmaple` and `tools/cmaple32/build/cmaple`: benchmark binaries; the scorer also uses `tools/treetime-2da9d25ce`
- `tools/env/pixi.toml`: environment with Python and NumPy for the scorer

Run one job at a time. To repeat a job, use a new seed or move the previous run directory.

1. Run `dev/bench/run_one.sh <dataset> <N> <tool> <seed>` for one timed build, or `dev/bench/driver.sh <jobs-file>` for a file with one space-separated job per line. Each build writes `runs/<dataset>/<N>/<tool>_s<seed>/`. Its last step writes `run.tsv`, the record of the attempt: a random attempt ID, the seed, the exit status, the time limit (`TIMEOUT`, default 3600 s), the wall time in seconds, the peak resident memory in KiB and the SHA-256 of the tree. A failed or timed-out build is a recorded result. A directory without `run.tsv` holds no complete attempt.
2. Run `dev/bench/score_all.sh` or `dev/bench/score_one.sh <run-dir>` to score the tree of each successful attempt. The scorer writes `score/` in the run directory, with `score/score.tsv` as its last step. It refuses to replace an existing `score/`; move it to score again.
3. Run `python -I dev/bench/table.py` to print the tables. A score joins an attempt only when its attempt ID and alignment hash match and the tree is unchanged. The build records the hashes of the alignment, builder and tree. If the alignment has changed, rebuild before scoring.

`driver.sh` and `score_all.sh` continue after a failed job and exit 1 at the end when a job failed.

## Scores

- **Parsimony**: the Fitch score of `fitch.py`, with gaps and `N` as missing data and a polytomy scored as a star. Columns where all sequences allow one common state cost nothing on any tree and are left out. The tip names must match the alignment names exactly and one to one.
- **Log-likelihood**: the sequence log-likelihood of `treetime optimize --no-indels` on the fixed topology: collapse, sibling merging and reversion hoisting are off, the loop starts from branch lengths estimated from the data (`--initial-branch-lengths always`), and it runs to its convergence rule (a change below 0.1, at most 10 iterations). The score is the highest log-likelihood that the loop evaluated, at full precision from `--output-tracelog`; `optimize` restores the branch lengths and rates of that evaluation for its outputs. The scorer fails unless the tree that the run writes has the clades of the input tree.
- **Remaining dependence on the builder**: `optimize` infers its model from Fitch counts weighted by the input branch lengths, and the loop stops before the exact optimum, so the score still depends a little on the lengths that the builder emitted ([kb/issues/N-optimize-results-depend-on-input-branch-lengths-that-the-initial-guess-replaces.md](../../kb/issues/N-optimize-results-depend-on-input-branch-lengths-that-the-initial-guess-replaces.md)).
- **Record**: `score/score.tsv` holds the attempt ID, the SHA-256 of the tree, alignment and scoring binary, both scores, the number of tips, scored columns and loop evaluations, the time and memory of the scoring run, and its full command. `optimize` takes a seed only with `--build-tree`, so the scoring run has none; the seed of the build is in `run.tsv`.
