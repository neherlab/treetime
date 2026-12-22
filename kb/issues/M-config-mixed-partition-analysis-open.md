# Mixed partitions cannot be configured in one analysis

`packages/app-commands/src/commands/shared/partition.rs` takes one run alphabet. The sequence partition settings do not include a discrete trait from mugration.

> [!IMPORTANT]
> **Decision required.** Keep sequence and trait fits in separate pipeline steps (`packages/app-cli/src/cli/pipeline/runner.rs`) or add a joint fit with shared parameters? Separate steps can share files but have separate objectives. In a joint fit, should lengths stay proportional across partitions or vary independently? See [kb/proposals/config-file-multi-partition.md](../proposals/config-file-multi-partition.md).
