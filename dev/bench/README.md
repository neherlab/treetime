# Large-scale tree-building benchmark

The scripts that produced [kb/reports/2026-12-19-large-scale-tree-building-benchmark.md](../../kb/reports/2026-12-19-large-scale-tree-building-benchmark.md).
They expect a working directory `.out/bench-large/` holding `<dataset>/subsets/<N>.fasta`,
a `tools/` folder with the binaries, and a `tools/env` pixi environment that provides
python and numpy for the scorer. Paths are absolute inside the scripts: edit `B` to move them.

- `run_one.sh <dataset> <N> <tool> <seed>` — one timed build, appends to `runs/summary.tsv`
- `driver.sh <jobs-file>` — runs a list of such jobs one at a time
- `score_one.sh <run-dir>` / `score_all.sh` — Fitch parsimony and the sequence log-likelihood
  of `optimize --max-iter 1`, appended to `runs/scores.tsv`
- `fitch.py` — Fitch parsimony of a tree on an alignment, gaps and `N` as missing data
- `table.py` — renders the two TSVs as the report's tables
