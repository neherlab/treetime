# The gamma shape search stops on a flat likelihood

When the mixture likelihood is flat around the start shape, the gamma shape search returns the start shape 1.0 as the optimum, also when a much smaller shape has a higher likelihood. The defect is in the shape search of every partition: a partition without a `--shared-params` group and a group that shares `gamma-shape` give the same wrong shape.

## Reproduction

`tree.nwk`:

```text
(A:5000,B:5000)root;
```

`a1.fasta` and `a2.fasta`, the same content:

```text
>A
ACGT
>B
CCGT
```

- Two partitions: `treetime ancestral --tree tree.nwk --alignment a1.fasta --alignment a2.fasta --model jc69 --model-params mu=1 --gamma-categories 4 --representation dense`, with partitions 1 and 2 in one `--shared-params` group for `gamma-shape`. The run logs gamma shape 1.0000 for both partitions
- One partition, `--alignment a1.fasta` without a share group, also gives gamma shape 1.0000

Expected (independent calculation of the JC69 mixture likelihood of one partition with the mean rates of the discrete gamma categories): the category rates at shape 1 are 0.13695, 0.47675, 1.0, and 2.38629, which match the run. The log likelihood is -11.090 at every shape from 0.3 to 100 and -9.035 at shape 0.04, for 2 and for 4 categories. The returned shape therefore loses at least 2.055 nats per partition.

## Cause

`fn optimize_gamma_shape()` calls `fn minimize_with_expanding_bracket()` directly ([packages/treetime/src/gtr/gamma_shape.rs#L19-L25](../../packages/treetime/src/gtr/gamma_shape.rs#L19-L25)). `fn bracket_minimum()` ([packages/treetime/src/gtr/expanding_bracket.rs#L65-L89](../../packages/treetime/src/gtr/expanding_bracket.rs#L65-L89)) steps 0.1 in ln shape on each side of the start (`SHAPE_STEP`). When neither step lowers the cost, it takes the three points as an interior bracket, and Brent's method returns the start. The rate search has a plateau exit (`fn continuation()` and `fn leave_plateau()` in `packages/treetime/src/gtr/refinement.rs`); the shape search has none.

All three callers use this search: the group estimate of `ancestral` without an estimated rate and the coordinate rounds with an estimated rate ([packages/treetime/src/ancestral/rates.rs#L134](../../packages/treetime/src/ancestral/rates.rs#L134), [packages/treetime/src/ancestral/rates.rs#L328](../../packages/treetime/src/ancestral/rates.rs#L328)), and `fn gamma_shape_estimates()` ([packages/treetime/src/partition/set.rs#L415](../../packages/treetime/src/partition/set.rs#L415)).

## Trigger

The defect needs every category saturated over ln shape +/- 0.1 around the start. The reproduction gets this from branch lengths that do not match the given rate; the run then also logs the warning that the given `mu` does not match the unit of the branch lengths.

## Fix direction

The shape search must leave a flat region around its start before it accepts a minimum, as the rate search tries to do. The rate search has its own defect in the plateau exit ([H-gtr-rate-search-skips-the-optimum-beyond-a-saturated-plateau.md](H-gtr-rate-search-skips-the-optimum-beyond-a-saturated-plateau.md)), so a plateau exit shared by both searches must not copy that defect. The method is open.

## Validation

- Add a flat objective with a lower region away from the start as a row of the existing shape search tests (`packages/treetime/src/gtr/__tests__/test_gamma_shape.rs`)
- Add the two-taxon case above with the independent likelihood calculation as the oracle, and show that both cases fail on the current code
