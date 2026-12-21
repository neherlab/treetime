"""Compare grouped and independent sparse SPR scoring on Linux. Run from the repo root."""

import argparse
import itertools
import json
import lzma
import math
import os
import random
import shutil
import statistics
import subprocess
import tempfile
from pathlib import Path


def check_ranking(binary: Path) -> None:
    """Check the prototype's ranking targets before timing it on other trees."""
    result = subprocess.run(
        [binary, "test_local_screen_", "--nocapture", "--test-threads=1"],
        capture_output=True, text=True,
    )
    if result.returncode:
        raise RuntimeError(result.stdout + result.stderr)
    metrics = {}
    for line in result.stderr.splitlines():
        if line.startswith("SCREEN_QUALITY "):
            _, case, *values = line.split()
            metrics[case] = tuple(map(float, values))
    if set(metrics) != {"shared", "short"}:
        raise ValueError(f"Missing screen comparisons: {metrics}")
    loss, median_error = metrics["shared"]
    (short_error,) = metrics["short"]
    if not (loss < 1e-3 and median_error < 1e-3 and short_error < 1e-5):
        raise ValueError(f"Local ranking missed its benchmark targets: {metrics}")


def prepare(case, directory):
    tree = directory / "bench.tree"
    alignment = directory / "bench.fa"
    if not case.startswith(("synthetic-", "star-")):
        source = Path("data") / case
        shutil.copyfile(source / "tree.nwk", tree)
        with lzma.open(source / "aln.fasta.xz") as src, alignment.open("wb") as dst:
            shutil.copyfileobj(src, dst)
        return
    _, degree, runs = case.split("-")
    tips = int(degree) if case.startswith("star-") else 128
    if tips < 3 or (int(degree) != tips and int(degree) not in (2, 4, 8, 16, 32, 64)):
        raise ValueError(f"Unsupported root degree {degree}")
    if runs[0] not in "GN" or not 0 <= int(runs[1:]) <= 100:
        raise ValueError(f"Unsupported synthetic fixture {case}")
    nodes = [f"s{i}:0.001" for i in range(tips)]
    while len(nodes) > int(degree):
        nodes = [f"({a},{b}):0.0002" for a, b in zip(nodes[::2], nodes[1::2])]
    tree.write_text("(" + ",".join(nodes) + ");")
    with alignment.open("w") as out:
        for i in range(tips):
            rng = random.Random(i)
            row = list("ACGT" * 1000)
            for x in [100 + (i ^ 4) // 2, 400 + i // 8, *rng.sample(range(800, 4000), 4)]:
                row[x] = "CGTA"[x % 4]
            for x in rng.sample(range(800, 3900), 4):
                n = int(runs[1:])
                row[x:x + n] = ("-" if runs[0] == "G" else "N") * n
            out.write(f">s{i}\n{''.join(row)}\n")


def run(args, directory, method):
    env = dict(os.environ, RAYON_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               SPR_INPUT=str(directory), SPR_METHOD=method, SPR_OUTPUT=str(directory / method),
               SPR_REFERENCE=str(directory / "grouped"), SPR_RADIUS=str(args.radius),
               SPR_SLACK=str(args.slack))
    cmd = ["time", "-f", "PEAK %M", args.binary, "benchmark_sparse_screen", "--ignored", "--nocapture"]
    result = subprocess.run(cmd, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode or "SCREEN " not in result.stdout:
        raise RuntimeError(result.stdout)
    lines = result.stdout.splitlines()
    fields = next(line.split()[1:] for line in lines if line.startswith("SCREEN "))
    tips, setup, screen, score, rss = map(int, fields)
    peak = next(int(line.split()[1]) for line in lines if line.startswith("PEAK "))
    return dict(tips=tips, setup_ms=setup / 1000, filter_ms=screen / 1000, score_ms=score / 1000,
                total_ms=(setup + score) / 1000, end_mib=rss / 1024, peak_mib=peak / 1024)


def compare(directory):
    errors, losses, misses, best, best3, home, searches = [], [], 0, 0, 0, 0, 0
    with (directory / "grouped").open() as ref, (directory / "local").open() as local:
        rows = zip(map(str.split, ref), map(str.split, local), strict=True)
        for _, batch in itertools.groupby(rows, key=lambda pair: pair[0][0]):
            searches += 1
            scores = []
            for a, b in batch:
                if a[:2] != b[:2]:
                    raise ValueError(f"Mismatched placement {a[:2]} versus {b[:2]}")
                g, s = float(a[2]), float(b[2])
                if not (math.isfinite(g) and math.isfinite(s)):
                    raise ValueError(f"Non-finite score at {a[:2]}")
                scores.append((g, s))
            if scores.pop(0) != (0, 0):
                raise ValueError("Expected home first")
            if not scores:
                continue
            errors.extend(abs(g - s) for g, s in scores)
            scores.sort(key=lambda pair: -pair[1])
            winner = max(g for g, _ in scores)
            loss = winner - scores[0][0]
            losses.append(loss)
            best += loss <= 1e-5
            best3 += winner - max(g for g, _ in scores[:3]) <= 1e-5
            home += max(0, winner) - (scores[0][0] if scores[0][1] > 0 else 0) <= 1e-5
            misses += (winner > 0.1) != (scores[0][1] > 0.1)
    if not errors:
        raise ValueError("No alternatives to compare")
    errors.sort()
    return dict(prunes=searches, alternatives=len(errors), nonempty=len(losses), best=best, top3=best3,
                with_home=home, threshold_disagreements=misses, max_loss=max(losses),
                median_error=statistics.median(errors), p95_error=errors[int(len(errors)*0.95)],
                max_error=errors[-1])


def benchmark(args, case, directory):
    prepare(case, directory)
    if case.startswith("star-"):
        trials = [run(args, directory, "star") for _ in range(args.repeats)]
        median = {key: statistics.median(row[key] for row in trials) for key in trials[0]}
        print(json.dumps(dict(case=case, placements=median["tips"] ** 2,
                              medians={"star": median}, trials={"star": trials})), flush=True)
        return
    timings = {"grouped": [], "local": []}
    for trial in range(args.repeats):
        for method in (["grouped", "local"] if trial % 2 == 0 else ["local", "grouped"]):
            timings[method].append(run(args, directory, method))
        current = compare(directory)
        if trial and current != quality:
            raise ValueError(f"Placement statistics changed across trials of {case}")
        quality = current
    medians = {method: {k: statistics.median(row[k] for row in rows) for k in rows[0]}
               for method, rows in timings.items()}
    print(json.dumps(dict(case=case, radius=args.radius, slack=args.slack, quality=quality,
                          medians=medians, trials=timings)), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("cases", nargs="+")
    parser.add_argument("--radius", type=int, default=2)
    parser.add_argument("--slack", type=int, default=1)
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    if args.repeats < 1 or args.radius < 1 or args.slack < 0:
        parser.error("Use positive repeats and radius, and nonnegative slack")
    args.binary = args.binary.resolve(strict=True)
    check_ranking(args.binary)
    for case in args.cases:
        with tempfile.TemporaryDirectory() as tmp:
            benchmark(args, case, Path(tmp))
