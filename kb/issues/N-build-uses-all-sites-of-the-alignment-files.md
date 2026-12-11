# A tree build uses every site of the alignment files

The tree build reads the whole alignment files and builds the topology from every site (`fn read_tree_and_records()` in `packages/app-commands/src/commands/shared/sequence_inputs.rs`); the partition selection of `--partition` applies afterwards, to the analysis on the built tree. Sites that a partition rule leaves out (a masked region, one CDS, codon positions) still shape the topology. The Nextstrain SARS-CoV-2 workflow masks problematic sites before its tree build: `augur tree --exclude-sites` with the file of `files.sites_to_mask` (`workflow/snakemake_rules/main_workflow.smk` of nextstrain/ncov at `8e16d949`).

> [!IMPORTANT]
> **Decision required.** Keep building from all sites, as v0 and augur build from the whole alignment, or build from the sites that the partitions select. A selection that keeps few sites gives a poorly resolved tree.
