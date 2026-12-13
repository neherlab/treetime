# Library messages show generated sequence names

TreeTime sends the sequences to the libraries under generated names `t0`, `t1`, ... and replaces each word `t<index>` in the log and error lines of the libraries with the sample name (`GENERATED_NAME` in `packages/treetime/src/build/library.rs`). Two cases go wrong:

- The IQ-TREE shim renames the sequences again to `s0`, `s1`, ... (`shim/iqtree/tt_iqtree.cpp` in `binarylandia/build_phylo`) and maps them back only in the returned tree, so IQ-TREE warnings about a sequence (identical sequences, too many gaps, composition test) name `s<index>`, which the user cannot match to the FASTA file. By contrast, the RAxML-NG shim (`shim/raxmlng/tt_raxmlng.cpp`) renames sequences to `@0`, `@1`, ... and maps `@<index>` back to the request names in log and error lines, while RAxML 8 and VeryFastTree keep the request's `t<index>` names directly
- Every word of the form `t<index>` with an index below the sample count is replaced by TreeTime (`GENERATED_NAME`), also when the word means something else in the message (for example an invalid model string such as `t0`)

## Fix direction

Map the names in the shim that renames them, or let the shim keep TreeTime's generated names, and replace only the generated names that the shim reports as names.
