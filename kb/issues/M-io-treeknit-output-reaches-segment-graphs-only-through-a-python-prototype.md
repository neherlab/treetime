# TreeKnit output reaches segment graphs only through a Python prototype

`--segment-trees` merges segment trees by the names of their internal nodes ([kb/algo/graph.md](../algo/graph.md#merging-trees-by-name)). TreeKnit writes one tree per segment with names that are local to each tree, and the maximum compatible clades (MCCs) of every pair of segments. The only step from this output to named trees is the prototype [test_scripts/treeknit_named_trees.py](../../test_scripts/treeknit_named_trees.py): it matches nodes pairwise by MCC leaves and joins the matches of all pairs into identities (union-find). It then splits the identities that hold two nodes of one tree or close a cycle back into one node per tree, which is a heuristic. On the H3N2 data in `data/flu/treeknit/` (HA, NA, PB1, PB2, 1564 leaves), 13 identities are split: 10 that held two nodes of one tree and 3 that closed a cycle.

So users of TreeKnit can run `--segment-trees` only with a test script whose identities depend on a heuristic. TreeTime also does not read an ARG as one file: the annotated network Newick with segment sets on the edges (`[&segments={0,1}]`, as CoalRe and treeknit-rs write it) is parsed by the Newick dialect tests, but no command takes it as segment input.

The heuristic belongs in TreeKnit: treeknit-rs has the same open problem for more than two trees, and its proposed fix (a union-find over the nodes of all trees, where a class with two nodes of one tree or a cycle is a conflict) is the algorithm of the prototype. TreeKnit does not write two pieces of information: one set of node identities over all segments, and the attachment points of reassortant lineages, which would also give the pass-through nodes that the merge now infers from topology ([H-graph-merge-reroutes-segment-edges-past-reassortments-in-complete-trees.md](H-graph-merge-reroutes-segment-edges-past-reassortments-in-complete-trees.md)).

> [!IMPORTANT]
> **Decision required.** The exchange format between TreeKnit and TreeTime:
>
> - Named segment trees, one per segment, with node names that TreeKnit makes consistent over all segments (the current input of `--segment-trees`)
> - One ARG file, such as annotated network Newick with segment sets on the edges, that TreeTime reads into a graph with edge scopes
>
> Both need global node identities from TreeKnit. The choice is shared with treeknit-rs.

## Validation

On `data/flu/treeknit/`: the TreeKnit output goes into `timetree --segment-trees` without the prototype, and `ancestral --segment-trees --method-anc parsimony` gives each segment, at every node of its input tree, the sequences of a run on that tree alone. The trees of the prototype meet this on the H3N2 data.
