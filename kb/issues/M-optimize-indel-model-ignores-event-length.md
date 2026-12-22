# The indel count model ignores event length

In `packages/treetime/src/optimize/indel.rs`, one long deletion and one short deletion give the same count.

> [!IMPORTANT]
> **Decision required.** Keep equal event weights, weight by length, split opening and extension terms, or model the indel process directly? Check branch-length error against known lengths. A weighted score and a count likelihood are not directly comparable.

[kb/proposals/optimize-indel-model-alternatives.md](../proposals/optimize-indel-model-alternatives.md)
