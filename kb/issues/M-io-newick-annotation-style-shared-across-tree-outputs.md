# Newick outputs share one annotation style

The shared `newick_annotations` field in `packages/app-commands/src/commands/shared/output_args.rs` prevents a single run from requesting a plain divergence tree and an annotated time tree.

> [!IMPORTANT]
> **Decision required.** Keep a shared style or select format variants independently for each tree? Separate output slots would also allow several styles of one tree in one run.

[kb/proposals/output-format-selection.md](../proposals/output-format-selection.md)
