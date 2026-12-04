# `homoplasy` statistics read the unit of the tree as substitutions per site

`homoplasy` multiplies the branch lengths by `--rescale` and reconstructs the ancestral sequences with a rate μ that it estimates from the data, so the reconstruction is correct on a tree in any unit. Its statistics read the rescaled branch lengths as expected substitutions per site and ignore the estimated μ. On a tree that is not in substitutions per site, such as a time tree in years without a matching `--rescale`, the statistics are wrong while the reconstruction is right.

## What is in place

- **Rescale**: `run_homoplasy()` multiplies every branch length by `--rescale` before the reconstruction ([packages/app-commands/src/commands/homoplasy/run.rs#L80](../../packages/app-commands/src/commands/homoplasy/run.rs#L80))
- **Statistics**: the terminal branch length uses `fn odd_substitution_probability()` of the rescaled branch length, -0.5 (e^{-2b} - 1) ([packages/treetime/src/homoplasy/pipeline.rs#L82-L111](../../packages/treetime/src/homoplasy/pipeline.rs#L82-L111)), and the report gives the total tree length in the same unit
- **Reconstruction**: `ancestral::pipeline::run()` estimates μ of each partition on the rescaled branch lengths ([kb/algo/gtr.md](../algo/gtr.md#rate-estimation-in-ancestral-and-homoplasy))
- **Divergence trees**: on the divergence tree of `data/dengue/2000`, μ is 1.006, and the report and the statistics equal those of a reconstruction with μ = 1
- **v0**: TreeTime v0 has `--rescale` and reads the rescaled branch lengths as substitutions per site

> [!IMPORTANT]
> **Decision required.** Compute the statistics from μ b with the estimated μ of each partition and keep `--rescale` for the tree outputs only, compute them from μ b and remove `--rescale` (v0 command lines that pass it then fail), or keep the statistics on the rescaled branch lengths and document that the input tree must be in substitutions per site.

## Validation

- `homoplasy` on the time tree of a `timetree` run and on its divergence tree gives the same statistics within the precision of the rate estimate

## Related

- [kb/algo/gtr.md](../algo/gtr.md#rate-estimation-in-ancestral-and-homoplasy) - the rate estimate of `ancestral` and `homoplasy`
