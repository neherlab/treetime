# Tree builder holds several copies of the whole alignment

The builder needs only the sparse query of each sample (its differences from the reference), but the commands read the whole alignment first and encode the queries afterwards. The peak memory of a build of `mpox/clade-ii/2000` is about 0.9 GB, most of it the alignment ([kb/proposals/native-parsimony-tree-builder.md](../proposals/native-parsimony-tree-builder.md), design axis B5).

## Location

`fn read_build_alignment()`: [`packages/app-commands/src/commands/shared/build_alignment.rs`](../../packages/app-commands/src/commands/shared/build_alignment.rs), which keeps every record of every file until the build starts.

## Fix direction

A streaming reader that encodes each sequence as it is read and drops the sequence text, the parsimony part of [kb/proposals/mutation-first-sequence-representation.md](../proposals/mutation-first-sequence-representation.md). The library methods need the full sequences and keep the current path.

## Status

Fixed for the native methods with one alignment file. `treetime build` hands the records to `fn build_tree_streamed()` as `fn stream_build_alignment()` reads them. `Samples::encode` ([`packages/treetime/src/build/samples.rs`](../../packages/treetime/src/build/samples.rs)) reads the first 100 records and takes the 3 with the fewest missing sites as seeds. The reference is the Fitch root of the seeds: their majority state. Every record is encoded against this reference in chunks of 100 and dropped. The seeds are placed first. Where no seed has a canonical state, the first chunk that observes the site sets the reference there to the state most of its records allow. Every query encoded before is missing at that site and placement has not started, so this back-fill changes nothing else. A placeholder state there instead made the first sample that observes the site pay a substitution, a spurious shared mutation until the first Fitch refresh: 130 of the 5746 of the placement on `mpox/clade-ii/2000`.

The build then never reads a sequence again. When a Fitch refresh moves the root, `Query::rebase` re-encodes each query at the sites where the root changed. A local rebuild rebases the queries of its leaves onto the state at the top of its ball instead of encoding the sequences again. Both re-encodings were `O(L)` per sample. They set the run time of builds on long genomes: the local rebuild encoded every leaf of every ball.

Measured on one machine (12 threads), base `3038023f4` against the streamed build, `--seed 1`, final parsimony score / wall time / peak RSS:

| Data                         | Before                  | After                   |
| ---------------------------- | ----------------------- | ----------------------- |
| `mpox/clade-ii/500`          | 1848 / 17.3 s / 202 MB  | 1848 / 1.7 s / 61 MB    |
| `mpox/clade-ii/2000`         | 5577 / 67.5 s / 791 MB  | 5577 / 8.9 s / 76 MB    |
| `sc2/5100`                   | 26417 / 77.7 s / 362 MB | 26412 / 35.6 s / 197 MB |
| `dengue/500`                 | 25172 / 10.2 s / 81 MB  | 25099 / 9.5 s / 65 MB   |
| `dengue/500`, `native-nj`    | 25139 / 12.0 s / 84 MB  | 25139 / 10.8 s / 65 MB  |
| `lassa/L/500`                | 80010 / 47.1 s / 106 MB | 79794 / 55.2 s / 99 MB  |

The scores differ because the seeds change the placement order. On `lassa/L/500` placement starts at a higher score (89582 against 88252), since a reference from three diverse seeds is far from most samples, and the search takes one more round. How the seeds and the reference are chosen is open.

Several alignment files, the library methods, and `--build-tree` of the other commands still read the whole alignment. The other commands also need the alignment after the build.

## Copies on the library path

With a library method, a build holds three to four copies of the alignment at the same time, also with one input file: the records of the files, the joined copy of `fn join_build_alignment()` (made also for one file), the `Request` strings of `fn build_with_library()` in `packages/treetime/src/build/library.rs`, and the copy of the shim (`sequence_storage` for IQ-TREE, the FASTA text for CMAPLE, the sequence copies for FastTree, whose library entry copies them once more). With the 4 GiB of a web module, four copies cap a library build at about 1 GB of alignment, about 33,000 SARS-CoV-2 genomes, before the library allocates its own state.

Measured peak memory of `treetime build --tree-builder native-parsimony` (a development release build, 20 threads, omega): 2.1 GB on `sc2/5100` (152 MB of alignment) and 2.7 GB on `mpox/clade-ii/2000` (392 MB of alignment). Both runs still included a branch-length step after the build that held one more copy.
