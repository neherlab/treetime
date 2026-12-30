"""Run both release benchmark adapters on fitted Newick and alignment pairs."""

import argparse
import csv
import math
import os
from pathlib import Path
from statistics import median
import subprocess


def run(binary, dataset):
    environment = dict(os.environ, ANCESTRAL_BENCH_DIR=str(dataset.resolve()),
                       RAYON_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    process = subprocess.run(
        [binary.resolve(), "--ignored", "--nocapture", "--test-threads", "1", "benchmark_ancestral_phases"],
        env=environment, capture_output=True, text=True, timeout=300,
    )
    lines = [line.split("\t")[1:] for line in process.stderr.splitlines()
             if line.startswith("ancestral_bench\t")]
    if process.returncode or len(lines) != 1:
        raise RuntimeError(f"{binary.name} on {dataset}\n{process.stdout}\n{process.stderr}")
    fitch, setup, marginal, likelihood = lines[0]
    if not math.isfinite(float(likelihood)):
        raise ValueError(f"{binary.name} on {dataset} gave {likelihood}")
    return int(fitch), int(setup), int(marginal), float(likelihood)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--old", type=Path, required=True)
    parser.add_argument("--current", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--repetitions", type=int, default=7)
    parser.add_argument("datasets", nargs="+", type=Path)
    args = parser.parse_args()
    if args.repetitions < 1:
        parser.error("--repetitions must be positive")
    binaries = [("old", args.old), ("current", args.current)]
    with args.output.open("w", newline="") as output:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(("dataset", "revision", "trial", "fitch_ns", "setup_ns", "marginal_ns", "log_likelihood"))
        for dataset in args.datasets:
            results = {name: [] for name, _ in binaries}
            for _, binary in binaries:
                run(binary, dataset)
            for trial in range(args.repetitions):
                for name, binary in (binaries if trial % 2 == 0 else reversed(binaries)):
                    row = run(binary, dataset)
                    results[name].append(row)
                    writer.writerow((dataset.name, name, trial + 1, *row))
                    output.flush()
            for name, rows in results.items():
                phases = [median(row[i] for row in rows) / 1e6 for i in range(3)]
                print(dataset.name, name, *(f"{ms:.3f}" for ms in phases), rows[0][3], flush=True)


if __name__ == "__main__":
    main()
