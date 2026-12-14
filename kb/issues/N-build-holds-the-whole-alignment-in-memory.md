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

A native build returns its samples, encoded against the root of the tree, in `BuiltTree::samples`. With the tree they give the Fitch partition of the alignment without the alignment: `fn fitch_partition()` ([`packages/treetime/src/build/fitch_partition.rs`](../../packages/treetime/src/build/fitch_partition.rs)) returns it with every node sequence empty but the root's. Fitch decides the substitutions and the gap state of each column on its own, so the existing passes run on the columns where some sample differs from the reference, the columns of a refresh, with gaps as gaps. At every other column the observed leaves share the reference state, so no substitution falls there. The node ranges come from the backward range rules (`fn backward_ranges()`, taken out of the Fitch backward pass) over the ranges of the samples. The compositions and the indels, the inserted states included, come from a depth-first walk with one sequence. The search itself treats gaps as unknown; each query keeps its gap ranges for this reconstruction.

The partition equals that of `fn create_fitch_partition()` on the built tree and the alignment, field by field, node sequences aside: on 200 random alignments with shared gap blocks (1807 indels, 388 insertions) and on zika, ebola, flu, RSV-A and `sc2/2844`. Its peak memory is that of a refresh. On top of the build it adds 6 MB and 1.3 s on `mpox/clade-ii/2000` (2611 nodes, 5091 indels) and 10 MB and 3.8 s on `sc2/5100`. With the alignment, `ancestral --method-anc parsimony` peaks at 2 GB on `mpox/clade-ii/2000`.

With `--build-tree` and a native method on one alignment file, `ancestral`, `optimize`, `timetree` and `homoplasy` keep the samples of the build with the alignment records (`AlignmentRecords.samples`, then `SequenceSource.samples`). A sparse partition that covers the whole alignment and every edge takes its Fitch partition from `fn fitch_partition()` instead of the leaf sequences (`PreparedPartition::new()` in [`packages/treetime/src/partition/create.rs`](../../packages/treetime/src/partition/create.rs)). `test_build_tree_samples.rs` in `packages/app-commands/src/commands/ancestral/__tests__/` checks that `ancestral` (native parsimony and NJ) and `optimize` write the same outputs as a run on the written tree. `--build-tree` takes one alignment file as one partition: several files, partition rules and a model file with several partitions are argument errors, until a partitioning step between reading the alignment and building the tree splits the samples.

With a native method these commands no longer read the alignment as records: `fn build_input_tree()` ([`packages/app-commands/src/commands/shared/built_tree.rs`](../../packages/app-commands/src/commands/shared/built_tree.rs)) streams the file into the build, as `treetime build` does, and keeps only the FASTA descriptions besides the samples. The source of the alignment (`fn sampled_source()` in [`packages/app-commands/src/commands/shared/sequence_inputs.rs`](../../packages/app-commands/src/commands/shared/sequence_inputs.rs)) holds the leaf names without sequences, and takes its length, output mask (`Samples::mask()`) and the count of variable sites of the partition log (`Samples::variable_columns()`) from the samples. The dense representation and the parsimony method of `ancestral` decode the leaf sequences from the samples when they build their partition (`Samples::fill_leaf_sequences()`); the decoded sequence equals the read one, and the mask and the variable columns equal those of the sequences (`test_prop_samples_decode.rs`, 200 random alignments with indels and four datasets). With a library method the commands read the records as before.

`ancestral --build-tree --tree-builder native-parsimony --seed 1 --output-node-data`, default sparse marginal reconstruction, one machine (12 threads), wall time / peak RSS; the node-data JSON and the tree are byte-identical before and after:

| Data                 | `build` alone  | Records read    | Streamed        |
| -------------------- | -------------- | --------------- | --------------- |
| `mpox/clade-ii/2000` | 7.0 s / 92 MB  | 55.9 s / 854 MB | 41.1 s / 411 MB |
| `sc2/5100`           | 30.1 s / 208 MB | 42.3 s / 533 MB | 34.1 s / 217 MB |

On `mpox/clade-ii/2000` the rest of the peak was not the sparse state but the group specs of the root, a polytomy of 292 children: about 10,000 specs with one factor per child, found by a linear search, 3 s and 85 MB per backward pass, freed at once and kept by jemalloc as dirty pages (the run peaked at 163 MB with `MALLOC_CONF=dirty_decay_ms:0,muzzy_decay_ms:0`). With specs that list only the factors that differ from the default (`fn group_specs()` in [`packages/treetime/src/partition/marginal/sparse/message.rs`](../../packages/treetime/src/partition/marginal/sparse/message.rs)) the run takes 13.9 s and 156 MB; the live heap peaks at 45 MB in a backward pass and holds 61 MB after the full update. None of the 10,000 root specs keeps a group: every profile is within the fold tolerance of the shared one, and the specs only account for their log-likelihood, 20.4 log units in all over 160,601 sites against the shared profiles.

## Copies on the library path

With a library method, a build holds three to four copies of the alignment at the same time, also with one input file: the records of the files, the joined copy of `fn join_build_alignment()` (made also for one file), the `Request` strings of `fn build_with_library()` in `packages/treetime/src/build/library.rs`, and the copy of the shim (`sequence_storage` for IQ-TREE, the FASTA text for CMAPLE, the sequence copies for FastTree, whose library entry copies them once more). With the 4 GiB of a web module, four copies cap a library build at about 1 GB of alignment, about 33,000 SARS-CoV-2 genomes, before the library allocates its own state.

Measured peak memory of `treetime build --tree-builder native-parsimony` (a development release build, 20 threads, omega): 2.1 GB on `sc2/5100` (152 MB of alignment) and 2.7 GB on `mpox/clade-ii/2000` (392 MB of alignment). Both runs still included a branch-length step after the build that held one more copy.
