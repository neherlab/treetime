# Native tree building has no separate site exclusion option

The [partition resolver](../../packages/treetime/src/partition/rule_item.rs) requires full coverage, including any fallback. The [partitioned build proposal](../proposals/partitioned-native-tree-building.md) keeps each column in exactly one partition. The current `--build-tree` path rejects partition rules. Neither behaviour provides a way to omit problematic sites from topology search while retaining them for later analysis.

The Nextstrain SARS-CoV-2 workflow masks problematic sites before its tree build: `augur tree --exclude-sites` with the file of `files.sites_to_mask` (`workflow/snakemake_rules/main_workflow.smk` of nextstrain/ncov at `8e16d949`).

> [!IMPORTANT]
> **Decision required.** Keep the full alignment for tree building or provide a separate exclusion mask. If a mask is supported, specify whether it applies to likelihood regrafting as well as initial placement and how to report a selection with little remaining information.
