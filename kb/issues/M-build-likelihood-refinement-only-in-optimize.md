# Where to expose future likelihood SPR refinement

The old regraft options were removed. The [new scope](../proposals/likelihood-spr-refinement.md) starts in optimize for both given and built trees. Direct builder access remains open.

> [!IMPORTANT]
> **Decision required.** Keep refinement in optimize or also offer it directly in build and the shared tree builder? The latter needs sparse partitions from the samples. The proposed rate partitions by Fitch changes per site depend on how the builder splits the data ([M-build-native-partitioned-placement.md](M-build-native-partitioned-placement.md)). See [kb/proposals/likelihood-spr-refinement.md](../proposals/likelihood-spr-refinement.md).
