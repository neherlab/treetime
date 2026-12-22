# Analysis commands cannot read an Auspice tree

The tree reader in `packages/treetime-io/src/tree.rs` dispatches to Newick or Nexus. The root sequence in `packages/treetime-io/src/auspice_types.rs` is optional.

> [!IMPORTANT]
> **Decision required.** Accept topology alone, require a complete mutation history and root for sequence analysis, or allow a separate alignment? Define how to preserve annotations and distinguish missing information from unchanged sites.

[kb/proposals/unified-input-format-support.md](../proposals/unified-input-format-support.md)
