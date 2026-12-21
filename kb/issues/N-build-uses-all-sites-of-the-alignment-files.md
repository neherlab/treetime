# A tree build uses every site of the alignment files

[The tree build](../../packages/app-commands/src/commands/shared/built_tree.rs) uses every site, whether it streams one native input or joins the alignment files by sample name. The analysis resolves the partition layout after building the tree, so the partition selection of `--partitions` (or the `partitions` key of an alignment item) applies only to the analysis on the built tree. Sites that a partition rule leaves out (a masked region, one CDS, codon positions) still shape the topology.

The Nextstrain SARS-CoV-2 workflow masks problematic sites before its tree build: `augur tree --exclude-sites` with the file of `files.sites_to_mask` (`workflow/snakemake_rules/main_workflow.smk` of nextstrain/ncov at `8e16d949`).

> [!IMPORTANT]
> **Decision required.** Three options remain, and they are different features:
>
> - Keep building from all sites, as v0 and augur build from the whole alignment
> - Build from the sites that the partitions select. A selection that keeps few sites gives a poorly resolved tree
> - Exclude the sites of a separate mask from the tree build, independent of the partitions, as `augur tree --exclude-sites` does
>
> With either selection, specify whether it applies to likelihood regrafting as well as to the initial placement, and how to report a selection with little remaining information.
