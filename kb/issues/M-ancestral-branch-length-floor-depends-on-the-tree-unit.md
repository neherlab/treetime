# The branch-length floor of the reconstruction depends on the unit of the tree

Without a model file, marginal reconstruction raises each shorter branch to a floor in the unit of the input tree. `ancestral` and `homoplasy` estimate each unspecified partition rate μ on the input branch lengths, so the floor in expected substitutions is μ times that value, and it changes with the unit of the tree. Scale invariance of the reconstruction therefore holds only for branches above the floor at both scales.

## What is in place

- **Floor**: `fn fix_branch_length()` ([packages/treetime/src/hacks/fix_branch_length.rs#L9-L12](../../packages/treetime/src/hacks/fix_branch_length.rs#L9-L12)) raises a branch to `MIN_BRANCH_LENGTH_FRACTION` (1e-3, [packages/treetime/src/constants.rs#L3](../../packages/treetime/src/constants.rs#L3)) of one mutation, that is 1e-3 / alignment length. The dense passes use the same value as `min_branch_length` ([packages/treetime/src/partition/marginal/shared/data.rs#L84-L86](../../packages/treetime/src/partition/marginal/shared/data.rs#L84-L86), set in [packages/treetime/src/partition/marginal/dense/partition.rs#L84](../../packages/treetime/src/partition/marginal/dense/partition.rs#L84))
- **Size in substitutions**: on a divergence tree μ is about 1, so the floor is about 1e-3 of one mutation. On a time tree in years μ is a rate per year (about 1e-3 for the bundled viruses), so the floor is about 1000 times smaller in substitutions
- **Measured comparison**: these runs compare trees, without isolating the effect of the floor. On the time trees of `timetree` runs with seed 42, the estimated μ reconstructs 4265 substitutions on `data/dengue/20` and 1228 on `data/ebola/362`, against 4268 and 1228 on their divergence trees ([kb/algo/gtr.md](../algo/gtr.md#rate-estimation-in-ancestral-and-homoplasy))

> [!IMPORTANT]
> **Decision required.** Apply the floor in expected substitutions, as max(b, floor / μ) per partition, so that it is the same number of substitutions at every tree scale, or keep it in the unit of the tree. The change needs a rule for a given μ = 0 and approval of new values in the mugration golden masters, because many branches of their divergence trees lie below the floor.

## Validation

- If the floor is in expected substitutions, a reconstruction of a tree with branches below the floor gives the same mutations and the same log-likelihood on branch lengths b and k b, for k from 1e-6 to 1e6

## Related

- [kb/algo/gtr.md](../algo/gtr.md#rate-estimation-in-ancestral-and-homoplasy) - the rate estimate of `ancestral` and `homoplasy`
