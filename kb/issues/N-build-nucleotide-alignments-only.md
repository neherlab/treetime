# Tree building accepts nucleotide alignments only

Every method stops on an alignment whose alphabet is not the nucleotide alphabet (`fn check_alignment()` in `packages/treetime/src/build/build_tree.rs`), and the shims of `binarylandia/build_phylo` pass DNA to each library (`-st DNA` for IQ-TREE, `SEQ_DNA` for CMAPLE, `-nt` for FastTree). IQ-TREE, FastTree, and CMAPLE support amino-acid alignments, and TreeTime reads them with `--alphabet aa`. The check runs after the alignment is read, not at argument parsing.

> [!IMPORTANT]
> **Decision required.** Add amino-acid tree building to the library methods (model names, shim options, a protein test per library), or keep nucleotide only and reject `--alphabet aa` with `--build-tree` and in `treetime build` at argument parsing.
