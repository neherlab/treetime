# Native tree building has no separate site exclusion option

The tree build joins the complete records of the alignment files and builds the topology from every site (`fn join_build_alignment()` in `packages/app-commands/src/commands/shared/build_alignment.rs`, called by `fn build_input_tree()` in `packages/app-commands/src/commands/shared/built_tree.rs` from `fn read_tree_and_records()` in `packages/app-commands/src/commands/shared/sequence_inputs.rs`); the partition selection of `--partitions` (or the `partitions` key of an alignment item) applies afterwards, to the analysis on the built tree. Sites that a partition rule leaves out (a masked region, one CDS, codon positions) still shape the topology. The Nextstrain SARS-CoV-2 workflow masks problematic sites before its tree build: `augur tree --exclude-sites` with the file of `files.sites_to_mask` (`workflow/snakemake_rules/main_workflow.smk` of nextstrain/ncov at `8e16d949`).

The Nextstrain SARS-CoV-2 workflow masks problematic sites before its tree build: `augur tree --exclude-sites` with the file of `files.sites_to_mask` (`workflow/snakemake_rules/main_workflow.smk` of nextstrain/ncov at `8e16d949`).

> [!IMPORTANT]
> **Decision required.** Keep the full alignment for tree building or provide a separate exclusion mask. If a mask is supported, specify whether it applies to likelihood regrafting as well as initial placement and how to report a selection with little remaining information.
