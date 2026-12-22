# Tree building accepts nucleotide alignments only

Every method stops on an alignment whose alphabet is not the nucleotide alphabet (`fn check_alphabet()` in `packages/treetime/src/build/build_tree.rs`), and the shims of `binarylandia/build_phylo` fix DNA for each library (`-st DNA` for IQ-TREE, `SEQ_DNA` for CMAPLE, `-nt` for FastTree and VeryFastTree, `--data-type dna` for RAxML-NG, and DNA-only `GTRCAT`/`GTRGAMMA` models for RAxML 8). All six upstream libraries (CMAPLE, IQ-TREE, FastTree, RAxML-NG, RAxML 8, and VeryFastTree) support amino-acid alignments, and TreeTime reads them with `--alphabet aa`. The check runs inside the build, not at argument parsing: before the first record with one alignment file in `treetime build` and with a native method in the other commands, and after the files are read in every other case.

> [!IMPORTANT]
> **Decision required.** Add amino-acid tree building to the library methods (model names, shim options, a protein test per library), or keep nucleotide only and reject `--alphabet aa` with `--build-tree` and in `treetime build` at argument parsing.
