# Different coefficient layouts share the name PartitionContribution

The variants of [OptimizationContribution](../../packages/treetime/src/partition/optimize/contribution.rs#L9-L12) wrap two types named `PartitionContribution`. The module path distinguishes them. [Dense extraction](../../packages/treetime/src/partition/optimize/dense.rs#L5-L18) stores a matrix with one row per site and implicit multiplicity one. [Sparse extraction](../../packages/treetime/src/partition/optimize/sparse.rs#L11-L33) stores a vector of coefficient rows with explicit multiplicities.

> [!IMPORTANT]
> **Decision required.** Distinct names such as `DensePartitionContribution` and `SparsePartitionContribution` would identify the layouts while retaining the enum. One shared vector of rows would remove the enum but would require splitting the dense matrix into separately allocated rows. The shared site iterator already exposes both layouts without that allocation.
