# Several alignment files of a tree build must hold the same samples

A tree build joins several `--alignment` files by sample name and stops when a file lacks a sample of another file (`fn check_same_samples()` in `packages/app-commands/src/commands/shared/build_alignment.rs`).

## Impact

Datasets with incomplete coverage cannot be built without editing the files: segmented viruses where some samples lack a segment, and gene sets where some genes are missing for some samples. Supermatrix phylogenetics usually fills a missing locus with unknown characters.

> [!IMPORTANT]
> **Decision required.** Keep the error, or fill the sites of a missing file with `N` for that sample. Filling builds such datasets; it can place samples with mostly missing data poorly, which the error now makes the user decide.
