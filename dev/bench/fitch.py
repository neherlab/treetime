"""Fitch parsimony score of a tree on a nucleotide alignment.

Gaps, N and other unknown characters are missing data (all states).
IUPAC ambiguity codes are the union of their states. A polytomy is
scored as a star (Hartigan's first pass): a node with k children
costs k - max_state_count per site. A column whose sequences all allow
one common state costs nothing on any tree, so only the other columns
are scored.

The tip names of the tree and the sequence names of the alignment must
match exactly and one to one. The Newick reader follows the rules of the
TreeTime reader: quoted labels with '' for a quote, nested comments in
brackets, no blanks inside unquoted labels. It rejects an incomplete tree.

With --same-clades, the run also fails unless OTHER has the same tips and
the same clades as TREE. Unary nodes, internal labels and branch lengths
are ignored.

Usage: python -I fitch.py TREE.nwk ALN.fasta [--same-clades OTHER.nwk]
Prints: <score> <n_tips> <n_scored_columns>
"""

import argparse
import sys
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path
from typing import NoReturn

import numpy as np

CODE = np.full(256, 15, dtype=np.uint8)
for ch, m in {
    "A": 1, "C": 2, "G": 4, "T": 8, "U": 8,
    "R": 5, "Y": 10, "S": 6, "W": 9, "K": 12, "M": 3,
    "B": 14, "D": 13, "H": 11, "V": 7,
}.items():
    CODE[ord(ch)] = m
    CODE[ord(ch.lower())] = m
STATE_BITS = np.array([1, 2, 4, 8], dtype=np.uint8)
DELIMITERS = frozenset("(),:;[]")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("tree", type=Path)
    parser.add_argument("alignment", type=Path)
    parser.add_argument("--same-clades", metavar="OTHER", type=Path)
    args = parser.parse_args()

    masks, n_columns = read_alignment(args.alignment)
    tree = read_tree(args.tree)
    if args.same_clades:
        other = read_tree(args.same_clades)
        if other.tips().keys() != tree.tips().keys():
            differ = sorted(other.tips().keys() ^ tree.tips().keys())[:3]
            raise InputError(f"{args.same_clades} and {args.tree} have different tips, for example {differ}")
        tip_index = {name: k for k, name in enumerate(tree.tips())}
        if other.clades(tip_index) != tree.clades(tip_index):
            raise InputError(f"{args.same_clades} has other clades than {args.tree}")
    tips = tree.tips()
    if tips.keys() != masks.keys():
        raise InputError(
            f"the tips of {args.tree} and the sequences of {args.alignment} differ: "
            f"tips without a sequence {sorted(tips.keys() - masks.keys())[:3]}, "
            f"sequences without a tip {sorted(masks.keys() - tips.keys())[:3]}"
        )
    leaf_masks = {v: masks[name] for name, v in tips.items()}
    print(tree.fitch_score(leaf_masks, n_columns), len(tips), n_columns)


def read_alignment(path: Path) -> tuple[dict[str, np.ndarray], int]:
    """Return the state masks of each sequence at the columns without a state common to all sequences."""
    names: set[str] = set()
    common = None
    for name, seq in _read_fasta(path):
        if name in names:
            raise InputError(f"{path}: sequence '{name}' appears twice")
        if common is not None and len(seq) != len(common):
            raise InputError(f"{path}: sequence '{name}' has {len(seq)} columns, the first has {len(common)}")
        names.add(name)
        mask = CODE[np.frombuffer(seq, dtype=np.uint8)]
        common = mask if common is None else common & mask
    if common is None:
        raise InputError(f"{path}: no sequences")
    columns = np.flatnonzero(common == 0)
    return {name: CODE[np.frombuffer(seq, dtype=np.uint8)[columns]] for name, seq in _read_fasta(path)}, len(columns)


def read_tree(path: Path) -> "Tree":
    tree = _NewickParser(path.read_text(encoding="utf-8"), path).parse()
    seen: set[str] = set()
    for name in (tree.names[v] for v in tree.order if not tree.children[v]):
        if name in seen:
            raise InputError(f"{path}: tip '{name}' appears twice")
        seen.add(name)
    return tree


@dataclass(frozen=True)
class Tree:
    """Children and tip name of each node, and the nodes in preorder from the root."""

    children: list[list[int]]
    names: list[str | None]
    order: list[int]

    def tips(self) -> dict[str, int]:
        """Return the node of each tip name, in postorder."""
        return {self.names[v]: v for v in reversed(self.order) if not self.children[v]}

    def fitch_score(self, leaf_masks: dict[int, np.ndarray], n_columns: int) -> int:
        score, state = 0, {}
        for v in reversed(self.order):
            ch = self.children[v]
            if not ch:
                state[v] = leaf_masks[v]
            elif len(ch) == 1:
                state[v] = state.pop(ch[0])
            else:
                counts = np.zeros((4, n_columns), dtype=np.int32)
                for c in ch:
                    counts += (state.pop(c)[None, :] & STATE_BITS[:, None]) > 0
                best = counts.max(axis=0)
                score += int((len(ch) - best).sum())
                state[v] = ((counts == best[None, :]) * STATE_BITS[:, None]).sum(axis=0).astype(np.uint8)
        return score

    def clades(self, tip_index: dict[str, int]) -> set[tuple[int, int]] | None:
        """Return the clades as intervals of tip_index, or None when a clade is not such an interval."""
        lo, hi, size, found = {}, {}, {}, set()
        for v in reversed(self.order):
            ch = self.children[v]
            if not ch:
                lo[v] = hi[v] = tip_index[self.names[v]]
                size[v] = 1
                continue
            lo[v] = min(lo[c] for c in ch)
            hi[v] = max(hi[c] for c in ch)
            size[v] = sum(size[c] for c in ch)
            if size[v] != hi[v] - lo[v] + 1:
                return None
            if size[v] > 1:
                found.add((lo[v], hi[v]))
        return found


class InputError(Exception):
    pass


def _read_fasta(path: Path) -> Iterator[tuple[str, bytes]]:
    """Yield (name, sequence); the name ends at the first space of the header, as in TreeTime."""
    name, chunks = None, []
    with path.open("rb") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(b">"):
                if name is not None:
                    yield name, b"".join(chunks)
                name, chunks = line[1:].split(b" ", 1)[0].decode(), []
                if not name:
                    raise InputError(f"{path}: a sequence has an empty name")
            elif name is not None:
                chunks.append(line)
            elif line:
                raise InputError(f"{path}: sequence data before the first header")
    if name is not None:
        yield name, b"".join(chunks)


class _NewickParser:
    def __init__(self, text: str, path: Path) -> None:
        self.text, self.path, self.i = text, path, 0
        self.children: list[list[int]] = []
        self.names: list[str | None] = []
        self.open: list[int] = []
        self.root: int | None = None

    def parse(self) -> Tree:
        text, n = self.text, len(self.text)
        expect_node, labelled, has_length = True, False, False
        while True:
            self._skip_blanks_and_comments()
            if self.i == n:
                self._fail("the tree does not end with ';'")
            c = text[self.i]
            if c == "(":
                if not expect_node:
                    self._fail("'(' follows a node")
                self.open.append(self._new_node())
                self.i += 1
            elif c in ",)":
                if expect_node:
                    self._fail("a tip has no name")
                if not self.open:
                    self._fail(f"'{c}' outside the parentheses")
                if c == ")":
                    self.open.pop()
                expect_node, labelled, has_length = c == ",", False, False
                self.i += 1
            elif c == ":":
                if expect_node:
                    self._fail("a tip has no name")
                if has_length:
                    self._fail("a node has two branch lengths")
                self.i += 1
                try:
                    float(self._word())
                except ValueError:
                    self._fail("a branch length is not a number")
                has_length = True
            elif c == ";":
                if expect_node or self.open:
                    self._fail("the tree ends before all nodes are closed")
                if text[self.i + 1 :].strip():
                    self._fail("text follows the end of the tree")
                return Tree(self.children, self.names, self._preorder())
            elif c in DELIMITERS:
                self._fail(f"unexpected '{c}'")
            else:
                if labelled or has_length:
                    self._fail("a node has two labels")
                label = self._quoted() if c == "'" else self._word()
                if expect_node:
                    self.names[self._new_node()] = label
                    expect_node = False
                labelled = True

    def _new_node(self) -> int:
        self.children.append([])
        self.names.append(None)
        v = len(self.children) - 1
        if self.open:
            self.children[self.open[-1]].append(v)
        elif self.root is None:
            self.root = v
        else:
            self._fail("a second tree starts")
        return v

    def _skip_blanks_and_comments(self) -> None:
        text, n = self.text, len(self.text)
        while self.i < n and (text[self.i].isspace() or text[self.i] == "["):
            if text[self.i] == "[":
                depth, self.i = 1, self.i + 1
                while depth and self.i < n:
                    depth += {"[": 1, "]": -1}.get(text[self.i], 0)
                    self.i += 1
                if depth:
                    self._fail("a comment is not closed")
            else:
                self.i += 1

    def _word(self) -> str:
        start, text = self.i, self.text
        while self.i < len(text) and text[self.i] not in DELIMITERS and not text[self.i].isspace():
            self.i += 1
        return text[start : self.i]

    def _quoted(self) -> str:
        parts, self.i = [], self.i + 1
        while True:
            j = self.text.find("'", self.i)
            if j < 0:
                self._fail("a quoted label is not closed")
            parts.append(self.text[self.i : j])
            self.i = j + 1
            if self.text[self.i : self.i + 1] != "'":
                return "".join(parts)
            parts.append("'")
            self.i += 1

    def _preorder(self) -> list[int]:
        order, stack = [], [self.root]
        while stack:
            v = stack.pop()
            order.append(v)
            stack.extend(self.children[v])
        return order

    def _fail(self, message: str) -> NoReturn:
        raise InputError(f"{self.path}: {message} at character {self.i + 1}")


if __name__ == "__main__":
    try:
        main()
    except InputError as error:
        sys.exit(f"fitch.py: {error}")
