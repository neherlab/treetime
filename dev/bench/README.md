# Large-scale tree-building benchmark

These scripts produced the tables in [kb/reports/2026-12-19-large-scale-tree-building-benchmark.md](../../kb/reports/2026-12-19-large-scale-tree-building-benchmark.md). They use `.out/bench-large/` in the repository root.

Install GNU time and timeout. Put `pixi` and `iqtree3` on `PATH`. Prepare the following paths under `.out/bench-large/`:

- `<dataset>/subsets/<N>.fasta`: input alignment
- `tools/treetime-2da9d25ce`, `tools/cmaple/build/cmaple` and `tools/cmaple32/build/cmaple`: benchmark binaries
- `tools/env/pixi.toml`: environment with Python and NumPy for the scorer

Run one job at a time. To repeat a job, use a new seed or move the previous run directory.

1. Run `dev/bench/run_one.sh <dataset> <N> <tool> <seed>` for one timed build, or `dev/bench/driver.sh <jobs-file>` for a file with one space-separated job per line. Each build adds a row to `runs/summary.tsv`.
2. Run `dev/bench/score_all.sh` or `dev/bench/score_one.sh <run-dir>` to add rows to `runs/scores.tsv`. The scorer uses `fitch.py` for parsimony and `optimize --max-iter 1 --no-indels` for sequence log-likelihood.
3. Run `python dev/bench/table.py` to print the tables.
