# Library methods and multi-file input buffer the whole alignment several times

A tree build with one alignment file and a native method reads one record at a time and keeps only the encoded samples (`fn build_tree_streamed()` in [`packages/treetime/src/build/build_tree.rs`](../../packages/treetime/src/build/build_tree.rs), `Samples::encode()` in [`packages/treetime/src/build/samples.rs`](../../packages/treetime/src/build/samples.rs)). Every other build holds full copies of the alignment:

- **Library methods**: `fn build_with_library()` in [`packages/treetime/src/build/library.rs`](../../packages/treetime/src/build/library.rs) copies each sequence into an owned `Request` string while the caller still holds the sequences, and the shim of the archive holds at least one more copy during the call
- **Several alignment files, any method**: `fn join_build_alignment()` in [`packages/app-commands/src/commands/shared/build_alignment.rs`](../../packages/app-commands/src/commands/shared/build_alignment.rs) builds the joined sequences while the records of all files are in memory. `treetime build` releases the records after the join
- **`--build-tree` with a library method or several files**: `fn build_input_tree()` in [`packages/app-commands/src/commands/shared/built_tree.rs`](../../packages/app-commands/src/commands/shared/built_tree.rs) keeps the records for the analysis and makes the joined copy also for one file

The copies of the shims: `sequence_storage` for IQ-TREE, the FASTA text for CMAPLE, the sequence copies for FastTree, whose library entry copies them once more, `library_request.sequences` and the in-memory `MSA` for RAxML-NG, the FASTA buffer of RAxML 8, and the upper-cased FASTA string of `fasta_of()` and the parsed copy for VeryFastTree.

## Impact

A library build holds three to four copies of the alignment at the same time. With the 4 GiB of a web module, four copies cap a library build at about 1 GB of alignment, about 33,000 SARS-CoV-2 genomes, before the library allocates its own state.

> [!IMPORTANT]
> **Investigation required.** The peak memory of these paths is not measured. Measure it for a library method with one file and for a native method with several files, for example on `data/sc2/5100` (152 MB of alignment) and `data/mpox/clade-ii/2000` (392 MB). For comparison, a streamed native build peaked at 197 MB and 76 MB there, measured before the encoding took the consensus of all records as its reference.

## Fix direction

- Let the library request borrow the sequences, or move them into the request, in place of the copy in `fn build_with_library()`
- Release the records of each file as the join consumes them
- Keep the sample order, the handling of duplicate names, the names, and the order of the files in the joined sequence
