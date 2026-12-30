"""Summarize exclusive times from the sparse round harness, one pass or round per file.

Example: python3 dev/bench/sparse_primitives.py --by operation run*.log
Use SPR_PRIMITIVES=summary or detail, SPR_ROUNDS=1 and --nocapture.
Only combine repetitions with the same input and instrumentation mode.
"""

import argparse
from collections import defaultdict
from pathlib import Path
from statistics import median


UNITS = {
    "Product": "operands",
    "Candidates": "operands",
    "Events": "events",
    "Labels": "positions",
    "References": "slots",
    "Layout": "operands",
    "Boundaries": "layers",
    "Endpoints": "endpoints",
    "Sweep": "distinct ends",
    "Grouped": "grouped specs",
    "Setup": "operands",
    "LogTables": "operands",
    "Defaults": "rows",
    "Specs": "specs",
    "Evaluate": "rows",
    "Empty": "sites",
    "Singleton": "sites",
    "Multiple": "sites",
    "Kept": "occupied rows",
    "Folded": "occupied rows",
    "Counts": "ranges",
    "Index": "tables",
    "Explicit": "positions",
    "Finish": "retained rows",
    "Gather": "positions",
    "Propagate": "explicit rows",
    "Trials": "rows",
    "Ridge": "rows",
    "Fit": "free arms",
    "FitScore": "partitions",
    "Contributions": "partitions",
    "PathNodes": "iterations",
    "Fragments": "fragments",
    "Literal": "letters",
}


def read(path, by):
    work = {}
    rows = defaultdict(lambda: [0, 0, 0])
    headers = 0
    text = path.read_text()
    for line in text.splitlines():
        if not line.startswith("primitive\t"):
            continue
        _, kind, arity, operation, calls, units, elapsed = line.split("\t")
        if kind == "kind":
            headers += 1
            continue
        work[kind, arity, operation] = (calls, units)
        key = {"operation": operation, "kind": kind, "arity": f"{kind}/{arity}"}[by]
        row = rows[key]
        if by == "operation" or operation == "Product":
            row[0] += int(calls)
            row[1] += int(units)
        row[2] += int(elapsed)
    if headers != 1 or not rows or "test result: ok." not in text:
        raise ValueError(f"{path} needs one complete profile from a successful run")
    return dict(rows), work


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("logs", nargs="+", type=Path)
    parser.add_argument("--by", choices=["operation", "kind", "arity"], default="operation")
    args = parser.parse_args()
    try:
        runs, counts = zip(*(read(path, args.by) for path in args.logs))
    except ValueError as error:
        parser.error(str(error))
    first = runs[0]
    for path, work in zip(args.logs, counts):
        if work != counts[0]:
            parser.error(f"work counts differ in {path}")
    elapsed = {k: median(run[k][2] for run in runs) for k in first}
    totals = [sum(row[2] for row in run.values()) for run in runs]
    print(f"Total seconds, median {median(totals)/1e9:.4f}, range {min(totals)/1e9:.4f} to {max(totals)/1e9:.4f}")
    print(f"{args.by:20} {'calls':>10} {'units':>12} {'ms':>10} {'share':>8} {'ns/call':>11} {'ns/unit':>11}")
    for key, ns in sorted(elapsed.items(), key=lambda pair: -pair[1]):
        calls, units, _ = first[key]
        unit = UNITS.get(key, "calls") if args.by == "operation" else "operands"
        per_call = f"{ns/calls:.1f}" if calls and ns else "-"
        per_unit = f"{ns/units:.1f}" if units and ns else "-"
        share = median(run[key][2] / total for run, total in zip(runs, totals))
        print(f"{key:20} {calls:10} {units:12} {ns/1e6:10.2f} {share:8.1%} {per_call:>11} {per_unit:>11}  {unit}")


if __name__ == "__main__":
    main()
