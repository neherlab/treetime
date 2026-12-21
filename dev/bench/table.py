"""Print the time, memory and score tables of the large tree-building benchmark.

Reads the record of every attempt (run.tsv) and of its score (score/score.tsv) in the run directories under
.out/bench-large/runs. A score joins an attempt only when it names that attempt and the tree that it scored is
still the tree of the attempt. Each cell lists every attempt with its seed, and adds the start of the attempt ID
when a seed has several attempts. Run directories without a record are listed on stderr.

Usage: python -I table.py
"""

import csv
import hashlib
import math
import sys
from collections import Counter
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

B = Path(__file__).resolve().parents[2] / ".out" / "bench-large"
TOOLS = ("tt_build", "tt_spr", "cmaple", "cmaple16", "iqtree")
KIB_PER_GIB = 2**20
TIMEOUT_STATUS = 124


def main() -> None:
    attempts = []
    for d in sorted(p for p in B.glob("runs/*/*/*") if p.is_dir()):
        if (d / "run.tsv").is_file():
            attempts.append(read_attempt(d))
        else:
            print(f"Skipping {d}: no run.tsv, so no complete attempt", file=sys.stderr)
    repeated = Counter((a.ds, a.n, a.tool, a.seed) for a in attempts)
    for ds in sorted({a.ds for a in attempts}):
        rows = [a for a in attempts if a.ds == ds]
        tools = [*TOOLS, *sorted({a.tool for a in rows} - set(TOOLS))]
        print(f"\n### {ds}: wall time / peak RSS\n")
        print_table(rows, tools, repeated, lambda a: True, time_cell)
        print(f"\n### {ds}: Fitch parsimony / sequence log-likelihood\n")
        print_table(rows, tools, repeated, lambda a: a.rc == 0, score_cell)


@dataclass(frozen=True)
class Attempt:
    attempt: str
    ds: str
    n: int
    tool: str
    seed: int
    start: str
    rc: int
    timeout_s: int
    wall_s: float | None
    rss_kib: int | None
    score: "Score | str"


@dataclass(frozen=True)
class Score:
    parsimony: int
    lnl: float


def read_attempt(d: Path) -> Attempt:
    run = read_record(d / "run.tsv")
    return Attempt(
        attempt=run["attempt"],
        ds=run["ds"],
        n=int(run["n"]),
        tool=run["tool"],
        seed=int(run["seed"]),
        start=run["start"],
        rc=int(run["rc"]),
        timeout_s=int(run["timeout_s"]),
        wall_s=float(run["wall_s"]) if run["wall_s"] else None,
        rss_kib=int(run["rss_kib"]) if run["rss_kib"] else None,
        score=read_score(d, run),
    )


def read_record(path: Path) -> dict[str, str]:
    with path.open(newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE))
    if len(rows) != 1:
        sys.exit(f"{path}: expected one record, found {len(rows)}")
    return rows[0]


def read_score(d: Path, run: dict[str, str]) -> "Score | str":
    """Return the score of the attempt, or why it has none."""
    path = d / "score" / "score.tsv"
    if run["rc"] != "0":
        return "no tree"
    if not path.is_file():
        return "not scored"
    if not (d / "tree.nwk").is_file():
        return "tree missing"
    score = read_record(path)
    tree_sha256 = hashlib.sha256((d / "tree.nwk").read_bytes()).hexdigest()
    if (
        score["attempt"] != run["attempt"]
        or score["aln_sha256"] != run["aln_sha256"]
        or not score["tree_sha256"] == run["tree_sha256"] == tree_sha256
    ):
        return "stale score"
    lnl = float(score["lnl"])
    if not math.isfinite(lnl):
        return "invalid score"
    return Score(parsimony=int(score["parsimony"]), lnl=lnl)


def print_table(
    rows: list[Attempt],
    tools: list[str],
    repeated: Counter,
    include: Callable[[Attempt], bool],
    cell: Callable[[Attempt], str],
) -> None:
    print("| N | " + " | ".join(f"`{t}`" for t in tools) + " |")
    print("|---|" + "---|" * len(tools))
    for n in sorted({a.n for a in rows}):
        cells = []
        for tool in tools:
            here = sorted(
                (a for a in rows if a.n == n and a.tool == tool and include(a)),
                key=lambda a: (a.seed, a.start),
            )
            cells.append("<br>".join(f"{label(a, repeated)}: {cell(a)}" for a in here) or "-")
        print(f"| {n:,} | " + " | ".join(cells) + " |")


def label(a: Attempt, repeated: Counter) -> str:
    return f"s{a.seed}" + (f" #{a.attempt[:8]}" if repeated[(a.ds, a.n, a.tool, a.seed)] > 1 else "")


def time_cell(a: Attempt) -> str:
    if a.rc == TIMEOUT_STATUS:
        return f">{a.timeout_s} s"
    if a.rc != 0:
        return f"exit {a.rc}"
    if a.wall_s is None or a.rss_kib is None:
        return "no time data"
    return f"{a.wall_s:.0f} s / {a.rss_kib / KIB_PER_GIB:.2f} GiB"


def score_cell(a: Attempt) -> str:
    return f"{a.score.parsimony} / {a.score.lnl:.2f}" if isinstance(a.score, Score) else a.score


if __name__ == "__main__":
    main()
