# The IQ-TREE library entry keeps identical sequences in the search

The in-process entry of IQ-TREE, `build_phylogenetic()` in `main/main.cpp#L3467` of IQ-TREE `6100a5f`, sets `Params::getInstance().ignore_identical_seqs = false` ("keep the identical seqs"). The standalone `iqtree3` removes identical sequences before the search and attaches them to the tree at the end. In process, every copy of an identical genome takes part in the parsimony start, the NNI search, and every likelihood evaluation.

> [!IMPORTANT]
> **Investigation required.** Time `treetime build --tree-builder iqtree` on `data/sc2/5100`, which holds many identical genomes, with the setting as it is and with identical sequences removed (a patch of the entry in `binarylandia/build_phylo`, or deduplication in TreeTime before the call with the copies attached afterwards), and compare the time, the tree, and the dating. Known reference: the `fast` preset takes about 15 minutes on `sc2/5100` with 8 threads, and more than 30 minutes on `mpox/clade-ii/2000`.

## Fix direction

When removal is faster and gives the same trees, remove identical sequences before the search and attach each copy as a zero-length sister of its representative.
