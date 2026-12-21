# The model document names its units and sites, and `ancestral --model-file` reuses it

The model document that `--output-model` writes describes the substitution models of a run without other files: the unit of branch length in which the rates apply, the sites of each partition, and the clock of a `timetree` run. `ancestral --model-file` reads it back and reconstructs with these models as given, on a tree in substitutions per site or, with the clock rate of a `timetree` document, on the time tree in years. On the time tree that `timetree` writes, `ancestral --model-file` reproduces the reconstruction of `timetree`. The v0 counterpart is the rounded text model that `--custom-gtr` reads back (see Reference behavior).

**Type**: New v1 feature with a scientific input contract (units, conversion of a time tree, models used without a fit).

**Status**: Approved on 2026-12-04.

## Rule

### Document

`struct ModelOutput` ([packages/treetime/src/gtr/get_gtr.rs](../../packages/treetime/src/gtr/get_gtr.rs)), written by `fn partition_models()` and `fn trait_model()` ([packages/app-commands/src/commands/shared/gtr_output.rs](../../packages/app-commands/src/commands/shared/gtr_output.rs)):

- **`branch_length_unit`**: `substitutions-per-site` or `years`, the unit of branch length in which the `mu` of every sequence model and the `indel_rate` of every alignment apply:
  - `optimize` and `timetree` write `substitutions-per-site`, the unit of their divergence lengths; `timetree --branch-length-mode input` reads its input tree in that unit
  - `ancestral` writes the `--branch-length-unit` of its input tree for the models that it fits, and the unit of the document for the models that it reads with `--model-file`
  - `mugration` writes no unit, because its document holds trait models only
- **`mu`**: expected substitutions per site per unit of branch length. **`indel_rate`**: expected insertion and deletion events per alignment file per unit of branch length. Both are in `branch_length_unit`
- **`clock`** (`timetree` only): `rate`, the final clock rate of the run in expected substitutions per site per year, and `relaxed`, true when the run used `--relax`. The rate of partition p per year is `clock.rate * mu`. With a relaxed clock, each branch has its own rate multiplier, which no output carries, so `clock.rate` alone does not convert the time tree
- **`site_ranges`** of each sequence model: the sites of the partition as 1-based columns of its alignment file, in the ranges `a`, `a-b` and `a-b\k` of `struct SiteRange` ([kb/decisions/multi-alignment-partitions.md](multi-alignment-partitions.md#resolution)); `sites` is their count
- **Scale of `mu`**: in `optimize` and `timetree`, the site-weighted mean of `mu` over the partitions is 1 ([kb/decisions/multi-alignment-partitions.md](multi-alignment-partitions.md#relative-rates)); with two or more partitions, `timetree --branch-length-mode input` scales the models of its saturation fit to that mean before it writes them. In `ancestral`, each partition keeps its own maximum-likelihood rate in the unit of the input tree
- The other fields: `alignments` (number, path, sites, indel rate of each file), and per model `partition`, `name`, `alignment`, `states`, `model_type`, `model_name`, `pi`, `W`, `n_states`, and `shared_params`, the share groups of the run, each with the partition numbers of its members and its parameters ([kb/algo/gtr.md](../algo/gtr.md#gtr-output))

### Reader

The types of the document deny unknown keys, in the JSON reader and in the schema (`deny_unknown_fields` on `struct ModelOutput` and every object type that it holds). A document with a key that the format does not define stops with "unknown field" and the name of the key. A `gamma` entry, which documents of runs with the former `--gamma-categories` hold, is such a key: read as its GTR alone, the partition would have the mean rate of the categories and a reconstruction other than that of the run that wrote the document ([kb/decisions/remove-discrete-gamma-rate-variation.md](remove-discrete-gamma-rate-variation.md)).

`fn read_model_document()` ([packages/treetime/src/gtr/model_document.rs](../../packages/treetime/src/gtr/model_document.rs)) parses a document into partition models. It checks the document as a whole before it builds a model, because the partition resolution reads no stored partition number or site count, and each error names the field:

- `branch_length_unit` is present, and `clock.rate` is finite and positive when `clock` is present
- `alignments` are numbered 1, 2, ... in order; the document has at least one sequence model and no `trait` entry ("the model document holds a trait model; --model-file reads sequence models")
- the `partition` numbers are 1, 2, ... in document order; each `alignment` of a model is listed in `alignments`; `sites` equals the number of columns that `site_ranges` cover

Then each model, with errors prefixed "In partition N of the model document":

- `states` equal the canonical characters of the run's alphabet, in order, and `n_states` matches
- `W` is square, with finite non-negative entries, an exactly zero diagonal and exact symmetry (`W[i][j] == W[j][i]`)
- `GTR::from_normalized()` ([packages/treetime/src/gtr/gtr.rs](../../packages/treetime/src/gtr/gtr.rs)) runs the parameter checks of `GTR::new()` (μ finite and at least 0), requires the sum of π and the mean rate of W under π to be 1 within `1e-12`, and keeps W, π and μ as given. `GTR::new()` would divide W by its mean rate and normalize π again, so a stored model would not read back bit-equal

The project JSON helpers write and read every `f64` bit-equal, so a written model reads back with bit-equal μ, W, π and transition matrices.

### `ancestral --model-file`

The arguments are in `struct ModelFileArgs` ([packages/app-commands/src/commands/ancestral/model_file.rs](../../packages/app-commands/src/commands/ancestral/model_file.rs)):

- **`--model-file`** conflicts with `--model`, `--model-params`, `--shared-params` and the `partitions` of an alignment item, because the document defines all of them. It and `--branch-length-unit` are argument errors with `--method-anc parsimony`, which uses no substitution model
- **Partitions**: one partition per sequence model, with the columns of its `site_ranges` in its alignment. The run needs as many `--alignment` files as the document lists, in the same order, each with the site count of the document; paths are not compared, because they differ between machines. `fn DocumentModels::partition_plans()` then runs the partition resolution of the run (bounds, overlap, coverage of every site)
- **Models as given**: each document model is the model source `GtrModel::Given` ([packages/treetime/src/gtr/get_gtr.rs](../../packages/treetime/src/gtr/get_gtr.rs)), next to `infer` and the named models. Its partition skips the Fitch fit and the rate estimate of `ancestral` ([packages/treetime/src/ancestral/plan.rs](../../packages/treetime/src/ancestral/plan.rs)), so the reconstruction estimates no parameter
- **`--branch-length-unit`** names the unit of the input tree, default `substitutions-per-site`. `fn DocumentModels::tree_branch_lengths()` brings the tree into the unit of the document before the reconstruction:
  - tree unit equal to the document unit: the lengths stay
  - tree in `years`, document in `substitutions-per-site` with `clock`: each length becomes max(length, 0) * `clock.rate`, as `timetree` computes its clock lengths; with `clock.relaxed` true, the run stops with an error that names the divergence tree (`--output-divergence-tree-nwk`) as the input to use
  - every other pair of units: the run stops with an error that names both units
- **Converted lengths**: the nucleotide reconstruction reads the converted lengths, so the branch-length floor and the warning of `fn warn_branch_lengths_beyond_substitutions()` act in the unit of the document. The output trees and the amino-acid reconstruction of `--translations` keep the input lengths
- **Output**: with `--output-model`, the run writes the models as it read them, with the `model_name`, `shared_params`, `branch_length_unit` and `clock` of the document, and without `indel_rate`, because `ancestral` has no indel term. A second `ancestral --model-file` run with this document on the same time tree therefore converts the tree once, with the same clock rate
- **Without `--model-file`**, `--branch-length-unit` only names the unit of the written document, because `ancestral` then estimates its rates in the unit of its tree ([kb/algo/gtr.md](../algo/gtr.md#rate-estimation-in-ancestral-and-homoplasy))

### Branch-length floor with several alignments

`ancestral` floors each partition at a fraction of one mutation of its alignment file, while `optimize` and `timetree` floor every partition at the total length of the run ([kb/decisions/multi-alignment-partitions.md](multi-alignment-partitions.md#total-length-and-branch-length-floor)). With one alignment the floors are equal. With several alignments, a reconstruction with the document of an `optimize` or `timetree` run can differ from the reconstruction of that run on branches shorter than the floor of the file.

## Reference behavior

- **v0** writes its one model as text, `str(gtr)` in `sequence_evolution_model.txt` ([packages/legacy/treetime/treetime/wrappers.py#L511-L516](../../packages/legacy/treetime/treetime/wrappers.py#L511-L516)), with μ rounded to 6 decimals and π and W to 4 decimals ([packages/legacy/treetime/treetime/gtr.py#L145-L164](../../packages/legacy/treetime/treetime/gtr.py#L145-L164)), and without unit, sites or clock. `--custom-gtr` reads this text back with `GTR.from_file()` ([packages/legacy/treetime/treetime/wrappers.py#L42-L53](../../packages/legacy/treetime/treetime/wrappers.py#L42-L53)) and builds the model with `GTR.custom()`, which normalizes it again, so a model read back is not the model that was written. v1 does not read the v0 text ([kb/algo/unimplemented.md](../algo/unimplemented.md#file-based-gtr-loading))
- **Other tools**: IQ-TREE and RAxML-NG reuse a fitted model through model strings with inline parameters; [kb/proposals/model-serialization-scalar.md](../proposals/model-serialization-scalar.md) holds the export to those formats

## Why

- **Units**: the likelihood depends only on the product of the rate and the branch length ([Felsenstein 1981](https://doi.org/10.1007/BF01734359)), so `mu` has a meaning only with the unit of the branch lengths that it multiplies. `ancestral` estimates `mu` per unit of its input tree, which can be a time tree, and `optimize` and `timetree` per substitution per site, so a document without the unit cannot be reused
- **Clock in the document**: the clock rate converts the time tree of `timetree` into the clock lengths on which its reconstruction ran ([kb/decisions/timetree-final-reconstruction-on-the-written-dates.md](timetree-final-reconstruction-on-the-written-dates.md)). With the clock in the document, the model and its time scale are in one place, and one document converts the tree of the same run
- **Site ranges**: a model belongs to the sites that it was fitted on. With the ranges, the document defines the partitions of the reconstruction, and the partition resolution checks them against the alignments with the rules of the `sites` of a partition rule
- **Models as given**: a fit or a rate estimate would change the models, and the reconstruction would no longer reproduce the run that wrote them
- **Exact read-back**: a reader that normalizes W and π again changes their last bits and the transition matrices; the bit-equal read-back lets a test compare a reconstruction with the run that wrote the document exactly

## Verification

- **Reader**: a valid document reads into the expected models, each check rejects its invalid field with its message, and an unknown key, a `gamma` entry among them, stops the read (`packages/treetime/src/gtr/__tests__/test_model_document.rs`); random valid models with 4 and 20 states read back with bit-equal μ, W, π and transition matrices (`test_prop_model_document_roundtrip` in `packages/treetime/src/gtr/__tests__/test_prop_model_document_roundtrip.rs`); JSON numbers read back bit-equal (`packages/treetime-utils/src/io/__tests__/test_prop_json_float_roundtrip.rs`)
- **Time tree**: `ancestral` with the document of a `timetree` run on its date branch lengths in years gives the sequences of `timetree`, its log-likelihoods within `1e-10`, and no warning (`test_model_document_on_the_time_tree_reproduces_the_timetree_reconstruction`); the divergence tree in substitutions per site and the same tree divided by c in years with `clock.rate = c` give equal sequences and bit-equal log-likelihoods (`test_model_document_converts_a_tree_in_years_with_its_clock_rate`), both in `packages/treetime/src/ancestral/__tests__/test_pipeline_model_document.rs`
- **Commands** (`packages/app-commands/src/commands/ancestral/__tests__/test_model_file.rs`): a second `ancestral` run with the document of the first writes byte-equal sequences, mutations and document (`test_model_file_reproduces_the_run_that_wrote_it`); the time tree file and the document of `timetree --confidence` give its sequences (`test_model_file_of_timetree_reconstructs_its_time_tree_through_files`); a document written from a `timetree` document keeps its unit and clock and gives the same sequences (`test_model_file_written_from_a_model_file_keeps_its_unit_and_clock`); each run that does not fit the document stops with its error (`test_model_file_rejects_a_document_that_does_not_fit_the_run`)
- **Writers**: a `timetree` document names `substitutions-per-site`, the clock rate of the run and `relaxed = false`, and the codon-position partitions cover each column once (`packages/app-commands/src/commands/timetree/__tests__/test_model_rate.rs`); `timetree --branch-length-mode input` writes the models of its Fitch fit on the input tree (`packages/treetime/src/timetree/__tests__/test_pipeline_input_models.rs`)

## Related

- [kb/proposals/model-serialization-scalar.md](../proposals/model-serialization-scalar.md) - exports to PAML and RAxML-NG
- [kb/decisions/multi-alignment-partitions.md](multi-alignment-partitions.md)
- [kb/decisions/timetree-model-update-in-each-round.md](timetree-model-update-in-each-round.md)
- [kb/decisions/tree-files-write-full-precision-branch-lengths.md](tree-files-write-full-precision-branch-lengths.md) - tree files carry the exact lengths that the conversion reads
