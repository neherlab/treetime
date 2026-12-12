# The rate search skips the optimum beyond a saturated plateau

When the start rate saturates every branch and the maximum likelihood rate lies far below the start, the rate search of `ancestral` can return the upper end of its range, mu = 1e20, instead of the optimum. The run warns that "the data do not bound the rate", and the reconstruction uses the wrong rate.

## Reproduction

`tree.nwk`:

```text
(A:5000000,B:5000000)root;
```

`aln.fasta`:

```text
>A
ACGTACGT
>B
CGTAACGT
```

```sh
treetime ancestral --tree tree.nwk --alignment aln.fasta --model jc69 --representation dense
```

The run logs `mu = 1.000000e20` with the warning that the data do not bound the rate, and the output model document holds `"mu": 1.0000000000000008E+20`.

Expected (analytical JC69 oracle): 4 of the 8 sites differ, so the maximum likelihood difference probability is p = 1/2. With p = 3/4 (1 - exp(-4/3 mu T)) and the path length T = 1e7, the optimum is mu = (3/4) ln 3 / 1e7 = 8.24e-8. Each pair of one matching and one differing site has the likelihood (1 - p)(p/3) = 1/12 at p = 1/2 and 1/16 at saturation (p = 3/4), so the returned rate loses 4 ln(4/3) = 1.151 nats.

## Cause

`fn estimate_rates_and_shapes()` starts the search with `RateRangeEdge::Expand { center }` at the rate of the model ([packages/treetime/src/ancestral/rates.rs#L43-L45](../../packages/treetime/src/ancestral/rates.rs#L43-L45)). `fn search_ln_rate()` ([packages/treetime/src/gtr/refinement.rs#L381-L400](../../packages/treetime/src/gtr/refinement.rs#L381-L400)) searches ln mu between ln(center) - ln(1e20) and ln(center) + ln(1e20) (`fn ln_rate_range()`, [packages/treetime/src/gtr/refinement.rs#L315-L328](../../packages/treetime/src/gtr/refinement.rs#L315-L328)).

At the start mu = 1 every branch is saturated, so the bracket search ends on a flat minimum. `fn continuation()` finds the upper end of the range flat with this minimum and calls `fn leave_plateau()` toward the lower end ([packages/treetime/src/gtr/refinement.rs#L438-L476](../../packages/treetime/src/gtr/refinement.rs#L438-L476)). `fn leave_plateau()` ([packages/treetime/src/gtr/refinement.rs#L489-L511](../../packages/treetime/src/gtr/refinement.rs#L489-L511)) samples ln mu at the offsets 0.1, 0.1 phi, 0.1 phi^2, ... from the start (`RATE_STEP`, and `STEP_GROWTH` = phi, the golden ratio) and stops at the first sample whose cost is not flat (`FLAT_COST_REL_TOL` = 1e-12). When that sample costs more than the plateau, the function returns `None`, and `fn continuation()` accepts the flat end of the range.

In the reproduction, the samples at the offsets 12.30 and 19.90 enclose the optimum at ln mu = -16.31. The sample at ln mu = -12.30 is still saturated, and the sample at ln mu = -19.90 has a lower likelihood than the plateau, so the search never evaluates the region of the optimum.

## Trigger

In this example the optimum lies more than a factor of 100,000 below the start. Saturation at the start can also occur on a tree in days with `mu` left out of the model parameters. The warning of `ancestral` for a given `mu` that does not match the branch length unit recommends this approach: "leave `mu` out of the model parameters, so that `ancestral` estimates the rate from the data" ([packages/treetime/src/ancestral/pipeline.rs#L113-L119](../../packages/treetime/src/ancestral/pipeline.rs#L113-L119)).

## Fix direction

Before the search accepts an end of the range, it must search the interval between the last flat sample and the first non-flat sample of `fn leave_plateau()` for a cost below the plateau. The method is open.

## Validation

- Add the two-taxon case above to the existing tests of the rate search (`packages/treetime/src/ancestral/__tests__/test_rate_and_shape_estimation.rs`), with the analytical optimum mu = (3/4) ln 3 / 1e7 as the oracle
- Show that the case fails on the current code
