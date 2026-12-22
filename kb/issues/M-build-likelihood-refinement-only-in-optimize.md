# Likelihood refinement of a built tree is available only in optimize

`packages/app-commands/src/commands/optimize/args.rs` accepts a regraft radius. `packages/app-commands/src/commands/build/args.rs` and `packages/app-commands/src/commands/shared/tree_builder.rs` expose builder settings without this step.

> [!IMPORTANT]
> **Decision required.** Keep refinement in optimize or also offer it directly in build and the shared tree builder? The latter needs sparse partitions from the samples. The proposed rate partitions by Fitch changes per site depend on how the builder splits the data ([M-build-native-partitioned-placement.md](M-build-native-partitioned-placement.md)). See [kb/proposals/likelihood-spr-refinement.md](../proposals/likelihood-spr-refinement.md).
