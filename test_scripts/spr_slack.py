"""Replay the SPRPATH lines from the exhaustive Rust search in DFS order."""

import argparse
import csv
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

EPS = 1e-9
SLACKS = (0, 1, 2, 4, 8, 16, 32)


@dataclass(frozen=True)
class Trial:
    child: str
    depth: int
    kind: str
    cost: int | None
    gain: float


def read_walks(path):
    walks = defaultdict(list)
    with path.open() as stream:
        for line in stream:
            if not line.startswith("SPRPATH "):
                continue
            _, key, radius, child, depth, *items = line.split()
            edge = []
            for item in items:
                kind, added, sites, gain = item.split(",")
                cost = int(added) if int(sites) or kind in ("Stay", "Retained") else None
                edge.append(Trial(child, int(depth), kind, cost, float(gain)))
            walks[key, int(radius)].append(edge)
    if not walks:
        raise ValueError(f"No SPRPATH records in {path}")
    return walks


def winner_path(edges):
    # The first geometry on each positive-depth edge is its interior.
    # Only strict ancestors can block access to the winning edge.
    stack = []
    trials = []
    for edge in edges:
        first = edge[0]
        if first.depth > len(stack):
            raise ValueError("Missing DFS parent")
        del stack[first.depth:]
        trials.extend((t, tuple(stack[1:])) for t in edge)
        stack.append(first)
    optimum = max(t.gain for t, _ in trials)
    winner, path = min(((t, p) for t, p in trials if t.gain >= optimum - EPS),
                       key=lambda pair: pair[0].depth)
    minimum = min((t.cost for t, _ in trials[1:] if t.cost is not None), default=0)
    return optimum, winner, path, minimum


def replay(edges, slack, baseline, stop):
    # A stop still evaluates its triggering edge. Candidate filtering
    # always walks the whole tree. No decision sees a skipped descendant.
    limit = float("inf") if baseline == "alternatives" else edges[0][0].cost
    blocked = None
    best = 0.0
    evaluated = visited = 0
    for edge in edges:
        first = edge[0]
        if blocked is not None and first.depth > blocked:
            continue
        blocked = None
        visited += int(first.depth > 0)
        for t in edge:
            if t.kind in ("Stay", "Retained"):
                continue
            if baseline != "stem" and t.cost is not None:
                limit = min(limit, t.cost)
            if stop or t.cost is None or t.cost <= limit + slack:
                evaluated += 1
                best = max(best, t.gain)
        if stop and first.depth and first.cost is not None and first.cost > limit + slack:
            blocked = first.depth
    return best, evaluated, visited


def analyze(key, radius, edges):
    stay = edges[0][0]
    if stay.kind not in ("Stay", "Retained") or stay.gain != 0 or any(e[0].depth == 0 for e in edges[1:]):
        raise ValueError("Expected exactly one stay per walk")
    optimum, winner, path, minimum = winner_path(edges)
    peak = max((t.cost for t in path if t.cost is not None), default=stay.cost)
    cost = winner.cost if winner.depth else None
    return dict(key=key, radius=radius, gain=optimum, child=winner.child, kind=winner.kind,
                depth=winner.depth, stem=stay.cost, minimum=minimum, cost=cost,
                winner_slack=None if cost is None else cost - minimum,
                stem_slack=None if cost is None else max(0, cost - stay.cost),
                barrier=max(0, peak - stay.cost),
                path=" ".join(str(t.cost) if t.cost is not None else "-" for t in path))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("log", type=Path)
    parser.add_argument("winners", type=Path)
    args = parser.parse_args()
    walks = read_walks(args.log)
    rows = [analyze(*key, edges) for key, edges in walks.items()]
    with args.winners.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    print("radius baseline policy slack cuts misses gain loss evaluated alternatives visited edges")
    for radius in sorted({r for _, r in walks}):
        sample = [edges for (_, r), edges in walks.items() if r == radius]
        gains = [winner_path(edges)[0] for edges in sample]
        alternatives = sum(sum(map(len, edges)) - 1 for edges in sample)
        total_edges = sum(len(edges) - 1 for edges in sample)
        for baseline in ("stem", "best", "alternatives"):
            for stop in (False, True):
                for slack in SLACKS:
                    results = [replay(edges, slack, baseline, stop) for edges in sample]
                    losses = [g - result[0] for g, result in zip(gains, results)]
                    print(radius, baseline, "stop" if stop else "filter",
                          slack, len(sample), sum(x > EPS for x in losses), f"{sum(gains):.8f}",
                          f"{sum(losses):.8f}", sum(x[1] for x in results), alternatives,
                          sum(x[2] for x in results), total_edges)


if __name__ == "__main__":
    main()
