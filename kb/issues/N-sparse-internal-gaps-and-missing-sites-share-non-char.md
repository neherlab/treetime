# Internal gaps and missing sites share the sparse non-character mask

The backward pass in `packages/treetime/src/partition/marginal/sparse/backward.rs` subtracts the no-data ranges from the non-character mask to find internal gaps with evidence below them.

> [!IMPORTANT]
> **Decision required.** Keep the separate handling of these sites or use only descendant evidence for marginal inference and apply resolved gaps at output? Compare posterior profiles and indel calls where a descendant has a residue below a gap.

[kb/proposals/sparse-missing-data-one-outside-carry.md](../proposals/sparse-missing-data-one-outside-carry.md)
