"""Fitch parsimony score of a tree on a nucleotide alignment.

Gaps, N and other unknown characters are missing data (all states).
IUPAC ambiguity codes are the union of their states. A polytomy is
scored as a star (Hartigan's first pass): a node with k children
costs k - max_state_count per site.

Usage: python -I fitch.py TREE.nwk ALN.fasta
Prints: <score> <n_tips> <n_variable_sites>
"""

import re
import sys

import numpy as np

CODE = np.full(256, 15, dtype=np.uint8)
for ch, m in {
    "A": 1, "C": 2, "G": 4, "T": 8, "U": 8,
    "R": 5, "Y": 10, "S": 6, "W": 9, "K": 12, "M": 3,
    "B": 14, "D": 13, "H": 11, "V": 7,
}.items():
    CODE[ord(ch)] = m
    CODE[ord(ch.lower())] = m
SINGLE = np.zeros(16, dtype=bool)
SINGLE[[1, 2, 4, 8]] = True


def read_fasta(path):
    name, chunks = None, []
    with open(path, "rb") as fh:
        for line in fh:
            line = line.rstrip(b"\r\n")
            if line.startswith(b">"):
                if name is not None:
                    yield name, b"".join(chunks)
                name, chunks = line[1:].split()[0].decode(), []
            else:
                chunks.append(line)
    if name is not None:
        yield name, b"".join(chunks)


def norm(name):
    return re.sub(r"[^A-Za-z0-9.]", "_", name)


def parse_newick(text):
    """Return (children list, leaf name per node); node 0 is the root."""
    children, names = [[]], [None]
    stack, cur, i, n = [], 0, 0, len(text)
    while i < n:
        c = text[i]
        if c == "(":
            children.append([])
            names.append(None)
            new = len(children) - 1
            children[cur].append(new)
            stack.append(cur)
            cur = new
            i += 1
        elif c == ",":
            parent = stack[-1]
            children.append([])
            names.append(None)
            new = len(children) - 1
            children[parent].append(new)
            cur = new
            i += 1
        elif c == ")":
            cur = stack.pop()
            i += 1
        elif c == ";":
            break
        elif c == ":":
            i += 1
            while i < n and text[i] not in ",();[":
                i += 1
        elif c == "[":
            i = text.index("]", i) + 1
        elif c == "'":
            j = text.index("'", i + 1)
            names[cur] = text[i + 1 : j]
            i = j + 1
        elif c.isspace():
            i += 1
        else:
            j = i
            while j < n and text[j] not in ",():;[":
                j += 1
            names[cur] = text[i:j].strip()
            i = j
    # the first "(" opened a child of the placeholder node 0: drop it
    if names[0] is None and len(children[0]) == 1:
        return children, names, children[0][0]
    return children, names, 0


def main(tree_path, aln_path):
    # pass 1: variable sites (two or more definite states among sequences)
    seen = None
    for _, seq in read_fasta(aln_path):
        m = CODE[np.frombuffer(seq, dtype=np.uint8)]
        single = np.where(SINGLE[m], m, 0)
        seen = single if seen is None else seen | single
    popc = np.unpackbits(seen[:, None], axis=1).sum(axis=1)
    var = np.flatnonzero(popc >= 2)

    leaf_masks = {}
    for name, seq in read_fasta(aln_path):
        leaf_masks[name] = CODE[np.frombuffer(seq, dtype=np.uint8)[var]]
    by_norm = {norm(k): k for k in leaf_masks}

    with open(tree_path) as fh:
        children, names, root = parse_newick(fh.read())

    def leaf(name):
        if name in leaf_masks:
            return leaf_masks[name]
        return leaf_masks[by_norm[norm(name)]]

    score, ntips = 0, 0
    bits = np.array([1, 2, 4, 8], dtype=np.uint8)
    state = {}
    order, stack = [], [root]
    while stack:
        v = stack.pop()
        order.append(v)
        stack.extend(children[v])
    for v in reversed(order):
        ch = children[v]
        if not ch:
            state[v] = leaf(names[v])
            ntips += 1
            continue
        if len(ch) == 1:
            state[v] = state.pop(ch[0])
            continue
        counts = np.zeros((4, len(var)), dtype=np.int32)
        for c in ch:
            m = state.pop(c)
            counts += (m[None, :] & bits[:, None]) > 0
        best = counts.max(axis=0)
        score += int((len(ch) - best).sum())
        state[v] = ((counts == best[None, :]) * bits[:, None]).sum(axis=0).astype(np.uint8)
    print(score, ntips, len(var))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
