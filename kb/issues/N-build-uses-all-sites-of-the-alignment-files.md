# Decide how site selection should affect tree construction

Resolving a [partition layout before native search](../../packages/app-commands/src/commands/shared/built_tree.rs) allows the builder to assign costs by class. Whether omitted columns should influence topology is a separate question. Check which columns contribute to initial placement and refinement for single and joined alignments and external builders.

The Nextstrain SARS-CoV-2 workflow masks problematic sites before its tree build: `augur tree --exclude-sites` with the file of `files.sites_to_mask` (`workflow/snakemake_rules/main_workflow.smk` of nextstrain/ncov at `8e16d949`).

> [!IMPORTANT]
> **Decision required.** Three options remain, and they are different features:
>
> - Keep building from all sites, as v0 and augur build from the whole alignment
> - Build from the sites that the partitions select. A selection that keeps few sites gives a poorly resolved tree
> - Exclude the sites of a separate mask from the tree build, independent of the partitions, as `augur tree --exclude-sites` does
>
> With either selection, specify how to report a selection with little remaining information.
