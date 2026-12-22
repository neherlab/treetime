# ARG Inference

v1 has no `arg` command. It puts all segments on one graph, with edge scopes that record which segments each edge carries, and its results differ from v0 `arg` by design: [kb/decisions/segment-graph-replaces-v0-arg-masks.md](../decisions/segment-graph-replaces-v0-arg-masks.md). Design: [kb/proposals/edge-scoped-inheritance.md](../proposals/edge-scoped-inheritance.md).

## Segment Graphs (v1)

- [x] Any number of named segment trees with one alignment each (`--segment-trees`, `--segment-alignments`) in `ancestral`, `optimize` and `timetree`; v0 takes exactly two trees and two alignments
- [x] `ancestral`: sequences and mutations of every segment
- [/] `optimize`: branch lengths shared by the segments of an edge, on a fixed topology ([kb/issues/M-optimize-segment-graphs-topology-fixed.md](../issues/M-optimize-segment-graphs-topology-fixed.md))
- [/] `timetree`: one date per node of the graph, only at a fixed clock rate ([kb/issues/M-timetree-segment-graphs-fixed-clock-only.md](../issues/M-timetree-segment-graphs-fixed-clock-only.md))

## v0 Features Without a Counterpart

- [ ] MCC (maximally compatible clades) file input (`--mccs`): v1 reads segment trees with consistent node names, and only a Python prototype turns TreeKnit output into them ([kb/issues/M-io-treeknit-output-reaches-segment-graphs-only-through-a-python-prototype.md](../issues/M-io-treeknit-output-reaches-segment-graphs-only-through-a-python-prototype.md))
- [ ] One time tree per segment tree, with its own clock rate, rerooting and coalescent prior (v0 runs `timetree` on each of the two trees)
