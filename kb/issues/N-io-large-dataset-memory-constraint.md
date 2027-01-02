# Large datasets require all sequences in memory simultaneously

Runs that read a tree with `--tree` load all sequences of every alignment file into memory before attachment, then copy them into partition data structures. For very large datasets, this memory requirement may exceed available RAM. Runs with several alignment files, with `--segment-trees`, or with a library tree builder do the same.

One case does not hold the alignment: with `--build-tree`, a native tree builder and one alignment file, the build encodes each record against a reference while it reads the file (`fn stream_build_alignment()` in [packages/app-commands/src/commands/shared/build_alignment.rs](../../packages/app-commands/src/commands/shared/build_alignment.rs), `fn Samples::encode()` in [packages/treetime/src/build/samples.rs](../../packages/treetime/src/build/samples.rs)), and sparse partitions with full graph inheritance can use these samples directly, including subsets of columns ([packages/treetime/src/partition/split.rs](../../packages/treetime/src/partition/split.rs)). Dense partitions and restricted inheritance still need decoded observations.

## Current flow

`fn SequenceInputs::read_files()` reads every `--alignment` file into a `Vec<FastaRecord>` [packages/app-commands/src/commands/shared/sequence_inputs.rs#L222-L228](../../packages/app-commands/src/commands/shared/sequence_inputs.rs#L222-L228). `fn read_sequence_source()` then pairs the records of each file with the leaves [packages/app-commands/src/commands/shared/sequence_inputs.rs#L342-L378](../../packages/app-commands/src/commands/shared/sequence_inputs.rs#L342-L378).

The records of all files must fit in memory together, and the paired sequences of every file stay in memory until the partitions are built. After attachment, sequences are copied or transformed into partition data structures, then the paired sequences are dropped.

## Memory characteristics

In the [scaling benchmark](../proposals/tree-builder-scaling-and-ground-truth.md) on 1,000 mpox genomes, the single-process native build and optimization peaked at **88.3 MiB**. Separate processes peaked at **66.7 MiB** for construction and **309.0 MiB** for optimization with a supplied tree. The initial and final Newick files each matched byte for byte across the two workflows. These are per-process peaks from one paired run with directed costs, seed 1, one thread, SPR enabled and indels disabled. The comparison measures the whole workflows and does not isolate the allocation responsible for the difference.

> [!IMPORTANT]
> **Investigation required.** The peak of twice the sequence data (FASTA records plus partition copies) is an estimate from the code structure. Earlier measurements included a tree build: `ancestral --build-tree --tree-builder native-parsimony` with sparse partitions peaked at 854 MB on `data/mpox/clade-ii/2000` (392 MB of alignment) and at 533 MB on `data/sc2/5100` (152 MB of alignment) when it read the records into memory, and at 411 MB and 217 MB with encoded samples. Measure the peak resident memory of `--tree` runs against the size of the decompressed alignment, for dense and sparse partitions.

1. Peak memory: estimated at 2x sequence data (FASTA records + partition copies)
2. Post-attachment: the paired sequences are dropped, partitions remain
3. Algorithm phase: partitions must remain in memory for random access during tree traversal

## Why dense partitions cannot stream

1. Tree-order access: algorithms traverse the tree in topological order (postorder, then preorder). Leaf data is accessed in tree-traversal order, not FASTA file order
2. Random access during traversal: backward and forward passes access arbitrary leaves based on tree structure

The check that all sequences of a file have one length does not prevent streaming: `fn Samples::encode()` checks each chunk of records against the first record.

## Scale considerations

| Sequences | Genome size | Raw data | Peak memory (2x estimate) |
| --------- | ----------- | -------- | -------------------- |
| 1,000     | 30 kb       | 30 MB    | 60 MB                |
| 10,000    | 30 kb       | 300 MB   | 600 MB               |
| 100,000   | 30 kb       | 3 GB     | 6 GB                 |
| 1,000,000 | 30 kb       | 30 GB    | 60 GB                |
| 10,000    | 4.4 Mb (TB) | 44 GB    | 88 GB                |

Pandemic-scale datasets (millions of SARS-CoV-2 genomes) or large bacterial genomes (tuberculosis at 4.4 Mb) can exceed typical workstation memory.

Public reports ask about TreeTime operation with approximately 10 million tips [[issue](https://github.com/neherlab/treetime/issues/207)] and 12.68 million tips [[issue](https://github.com/neherlab/treetime/issues/343)]. A maintainer stated that the Python implementation would not work with more than a few thousand tips [[comment](https://github.com/neherlab/treetime/issues/207#issuecomment-1240512184)]. These reports establish the user-facing scale requirement; the Rust peak-memory mechanism described here is implementation-specific.

## Possible approaches

### Encoded samples for `--tree` runs

Encode each record against a reference while the file is read, as `--build-tree` does with one file and a native builder, and build the sparse partitions from the samples. The reader and the partition input (`SequenceSource.samples`) exist. Dense partitions, restricted inheritance and several files need the decoded sequences or an extension of the samples.

### Indexed FASTA with lazy loading

First pass: scan FASTA, build index mapping sequence name to file byte offset. Store only the index in memory. During attachment: seek to offset, read single sequence on demand.

Requires a FASTA reader that supports seeking; `fn fasta_records()` reads the input once from start to end.

### Memory-mapped FASTA

Use `memmap2` crate to memory-map the FASTA file. The operating system handles paging, and sequences are accessed as slices without explicit loading.

Requires parsing directly from memory-mapped slices.

### Sparse representation throughout

For mutation-annotated inputs (UShER MAT, Auspice JSON), never materialize full sequences. Store only root sequence plus per-edge mutations. Derive sequence at any node by traversing the path from root.

This is how UShER handles millions of SARS-CoV-2 genomes in compact form.

### External storage

Store sequences in a key-value database (SQLite, RocksDB) indexed by name. Random access without full dataset in memory.

Adds external dependency and I/O overhead.

## Related issues

- [N-io-multi-segment-genome-input.md](N-io-multi-segment-genome-input.md) - runs over several segment trees, which read one alignment per segment
- [N-build-library-and-multi-file-builds-buffer-the-alignment.md](N-build-library-and-multi-file-builds-buffer-the-alignment.md) - buffered alignments of the tree build

## Related documentation

- [kb/decisions/multi-format-tree-io.md](../decisions/multi-format-tree-io.md) - UShER MAT format stores mutations, not full sequences

## Proposed implementation plan

The approach under "Possible approaches" needs a measurement first and then a choice by the team; the plan stops at that choice.

1. Measure: build the release binary through `./dev/docker/run just`, then run `/usr/bin/time -v` (or `dev/profile`) on the host for `treetime ancestral` and `treetime timetree` with `--tree` on `data/sc2/5100` and `data/mpox/clade-ii/2000`, dense and sparse. Record the maximum resident set size against the size of the decompressed alignment. This resolves the Investigation required block above and replaces the "2x estimate" column of the scale table with measured ratios
2. Locate the peak: run a heap profiler (for example `heaptrack` on the host binary) on the same runs and name the allocations at the peak: `Vec<FastaRecord>` from `fn SequenceInputs::read_files()` (`packages/app-commands/src/commands/shared/sequence_inputs.rs`), the paired sequences, or the partition structures
3. Cheap fix when the FASTA records and the partition copies overlap at the peak: read each `--alignment` file only when its partition is built, and move its records into the partition, so that the peak holds one copy. Test: an existing ancestral run on a multi-file input gives the same output (oracle: output of the run before the change, compared byte for byte with `just smoke`)
4. Choice of a streaming approach (encoded samples, indexed FASTA, memory-mapped FASTA, sparse representation throughout, external storage): write the options with the measured numbers into a `> [!IMPORTANT]` **Decision required.** block of this issue, because each option changes the input architecture
5. Validate: repeat step 1 and report the peak before and after
