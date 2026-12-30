#!/usr/bin/env python3
"""Draw nested random prefixes from an aligned FASTA and Nextclade QC table."""

import argparse
from collections import Counter
from contextlib import contextmanager
from pathlib import Path
import random
import subprocess
import sys


@contextmanager
def reader(path):
    if path.suffix == ".zst":
        with subprocess.Popen(["zstd", "-qdc", str(path)], stdout=subprocess.PIPE,
                              bufsize=1024 * 1024) as proc:
            with proc.stdout as stream:
                yield stream
            if proc.wait():
                raise RuntimeError(f"Could not decompress {path}")
    else:
        with path.open("rb") as stream:
            yield stream


def qc_index(path):
    # A Nextstrain header may use either the strain or the GenBank accession.
    index = {}
    with reader(path) as stream:
        fields = next(stream).rstrip(b"\r\n").split(b"\t")
        if b"qc.overallStatus" in fields:
            names, qc = ["seqName"], "qc.overallStatus"
        else:
            names, qc = ["strain", "genbank_accession"], "QC_overall_status"
        ids = [fields.index(name.encode()) for name in names if name.encode() in fields]
        status = fields.index(qc.encode())
        if not ids:
            raise ValueError(f"No identifier column in {path}")
        split_limit = max(ids + [status]) + 1
        for line in stream:
            row = line.rstrip(b"\r\n").split(b"\t", split_limit)
            value = row[status].lower()
            for i in ids:
                key = row[i]
                if key and key != b"?":
                    if key in index and index[key] != value:
                        index[key] = b"conflicting"
                    else:
                        index[key] = value
    return index


def fasta(stream):
    name = None
    lines = []
    for line in stream:
        if line.startswith(b">"):
            if name is not None:
                yield name, b"".join(lines)
            name = line[1:].strip()
            lines = []
        elif line.strip():
            lines.append(line.strip())
    if name is not None:
        yield name, b"".join(lines)


def sample(alignment, qc, length, limit, seed):
    rng = random.Random(seed)
    counts = Counter()
    selected = []
    eligible = 0
    for number, (name, seq) in enumerate(fasta(alignment), 1):
        if number % 1000000 == 0:
            print(f"{number:,} alignments processed", file=sys.stderr, flush=True)
        if len(seq) != length:
            raise ValueError(f"{name!r}: expected {length} aligned sites, got {len(seq)}")
        status = qc.get(name, b"unmatched")
        if status not in (b"good", b"mediocre"):
            counts[status.decode() or "missing"] += 1
            continue
        # Count only unambiguous aligned bases. Integer arithmetic includes exactly 80%.
        called = length - len(seq.translate(None, b"ACGTacgt"))
        if 5 * called < 4 * length:
            counts["short"] += 1
            continue
        eligible += 1
        counts[status.decode()] += 1
        # Reservoir sampling gives every eligible genome the same inclusion probability.
        record = (name, seq, status, called)
        if limit is None or len(selected) < limit:
            selected.append(record)
        else:
            slot = rng.randrange(eligible)
            if slot < limit:
                selected[slot] = record
    rng.shuffle(selected)
    if not selected:
        raise ValueError(f"No eligible sequences: {counts}")
    if len(set(r[0] for r in selected)) != len(selected):
        raise ValueError("Duplicate FASTA IDs in sample")
    print(f"Eligible {eligible:,} / {sum(counts.values()):,}: {dict(counts)}", flush=True)
    return selected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("alignment", type=Path)
    parser.add_argument("metadata", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--length", type=int, required=True)
    parser.add_argument("--sizes", type=int, nargs="+", default=[])
    parser.add_argument("--all", action="store_true",
                        help="also retain and write the entire eligible pool in memory")
    parser.add_argument("--seed", type=int, default=20261218)
    args = parser.parse_args()
    if not args.sizes and not args.all:
        parser.error("specify --sizes or --all")
    if any(n <= 0 for n in args.sizes) or args.length <= 0:
        parser.error("length and sizes must be positive")
    qc = qc_index(args.metadata)
    print(f"Indexed {len(qc):,} identifiers", flush=True)
    with reader(args.alignment) as stream:
        limit = None if args.all else max(args.sizes)
        records = sample(stream, qc, args.length, limit, args.seed)
    args.output.mkdir(parents=True, exist_ok=True)
    with (args.output / "sample.tsv").open("wb") as out:
        out.write(b"id\tqc\tcalled_bases\n")
        for name, _, status, called in records:
            out.write(b"%s\t%s\t%d\n" % (name, status, called))
    for n in sorted(set(args.sizes) | {len(records)}):
        if n > len(records):
            print(f"Skipping {n:,}: only {len(records):,} available")
            continue
        path = args.output / f"{n}.fasta"
        with path.open("wb") as out:
            for name, seq, _, _ in records[:n]:
                out.write(b">" + name + b"\n" + seq + b"\n")
        print(path, flush=True)


if __name__ == "__main__":
    main()
