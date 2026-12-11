# CMAPLE fails on mpox/clade-ii/2000

`treetime build --tree-builder cmaple` stopped with exit status 1 on `data/mpox/clade-ii/2000` (1,989 genomes of 197,209 sites) in the dating calibration of the tree-building methods (a development release binary, seed 1, 8 threads; table in [kb/decisions/tree-building-methods.md](../decisions/tree-building-methods.md)). The error message was not recorded, and the cause is not traced.

> [!IMPORTANT]
> **Investigation required.** Rerun the build, record the message, and find whether the failure comes from the genome length, the gap structure, a resource limit of the shim, or CMAPLE itself; then fix it in `binarylandia/build_phylo` or report it as a clear error.

## Impact

CMAPLE, the method designed for large sets of closely related genomes, fails on one of the long-genome datasets of the repository.
