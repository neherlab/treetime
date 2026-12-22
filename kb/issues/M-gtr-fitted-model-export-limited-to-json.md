# Fitted model export is limited to the JSON model document

The model document stores each partition's model and site ranges (`packages/treetime/src/gtr/model_document.rs`). The RAxML-NG string builder in `packages/treetime/src/build/library_params/raxml_ng_model.rs` takes build parameters, not a fitted model.

> [!IMPORTANT]
> **Decision required.** Which exports should TreeTime support: PAML triangular matrices, RAxML-NG model strings, both, or neither? Check parser support by alphabet and compare normalized rate matrices after import. Neither example carries the scalar rate separately.

[kb/proposals/model-serialization-scalar.md](../proposals/model-serialization-scalar.md)
