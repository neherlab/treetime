# Tree builder holds several copies of the whole alignment

The builder needs only the sparse query of each sample (its differences from the reference), but the commands read the whole alignment first and encode the queries afterwards. The peak memory of a build of `mpox/clade-ii/2000` is about 0.9 GB, most of it the alignment ([kb/proposals/native-parsimony-tree-builder.md](../proposals/native-parsimony-tree-builder.md), design axis B5).

## Location

`fn read_build_alignment()`: [`packages/app-commands/src/commands/shared/build_alignment.rs`](../../packages/app-commands/src/commands/shared/build_alignment.rs), which keeps every record of every file until the build starts.

## Fix direction

A streaming reader that encodes each sequence as it is read and drops the sequence text, the parsimony part of [kb/proposals/mutation-first-sequence-representation.md](../proposals/mutation-first-sequence-representation.md). The library methods need the full sequences and keep the current path.

> [!IMPORTANT]
> **Investigation required.** Measure the peak memory of `treetime build --tree-builder native-parsimony` on `mpox/clade-ii/2000` and `sc2/4500` with the production builder; the 0.9 GB comes from the prototype.

## Copies on the library path

With a library method, a build holds three to four copies of the alignment at the same time, also with one input file: the records of the files, the joined copy of `fn join_build_alignment()` (made also for one file), the `Request` strings of `fn build_with_library()` in `packages/treetime/src/build/library.rs`, and the copy of the shim (`sequence_storage` for IQ-TREE, the FASTA text for CMAPLE, the sequence copies for FastTree whose library entry copies them once more, `library_request.sequences` plus the in-memory `MSA` for RAxML-NG, the FASTA buffer of RAxML 8, and the upper-cased FASTA string of `fasta_of()` plus VeryFastTree's parsed copy). With the 4 GiB of a web module, four copies cap a library build at about 1 GB of alignment, about 33,000 SARS-CoV-2 genomes, before the library allocates its own state.

Measured peak memory of `treetime build --tree-builder native-parsimony` (a development release build, 20 threads, on a build host): 2.1 GB on `sc2/5100` (152 MB of alignment) and 2.7 GB on `mpox/clade-ii/2000` (392 MB of alignment). Both runs still included a branch-length step after the build that held one more copy.
