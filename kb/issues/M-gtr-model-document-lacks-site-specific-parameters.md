# The model document lacks site-specific parameters

Each partition in `packages/treetime/src/gtr/model_document.rs` holds a scalar GTR. The model itself is tracked in [M-gtr-site-specific-model-not-implemented.md](M-gtr-site-specific-model-not-implemented.md).

> [!IMPORTANT]
> **Decision required.** Store per-site frequencies and rates inline or in a linked file? Define scale, alphabet order, validation on load and whether to support IQ-TREE profiles, which omit rates and exchangeabilities.

[kb/proposals/model-serialization-site-specific.md](../proposals/model-serialization-site-specific.md)
