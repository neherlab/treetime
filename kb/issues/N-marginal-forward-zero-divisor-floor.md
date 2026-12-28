# Marginal forward pass divides in probability space with a zero-divisor floor

> [!IMPORTANT]
> **Investigation required.** No wrong result is shown. Reproduce the reachable zero patterns of numerator and divisor together, derive the intended cavity-message semantics, and compare the dense forward profiles with a log-space recomputation, as listed under "Investigation required".

The dense and discrete forward passes form the message to a child by dividing the node posterior by the message from that child, in plain probability space, through one shared helper: `fn divide_out_value()` returns `value / divisor.max(f64::MIN_POSITIVE)` [packages/treetime/src/partition/marginal/shared/normalize.rs#L55-L57](../../packages/treetime/src/partition/marginal/shared/normalize.rs#L55-L57), called by `fn divide_out()` [packages/treetime/src/partition/marginal/shared/normalize.rs#L49-L53](../../packages/treetime/src/partition/marginal/shared/normalize.rs#L49-L53). The sparse forward pass no longer divides in probability space: it multiplies the other messages directly, and at polytomies of four or more children subtracts the child's logs from a log-space product, with a finite `LOG_ZERO` for zero probabilities ([message.rs](../../packages/treetime/src/partition/marginal/sparse/message.rs)); see [M-marginal-cavity-sentinel-loses-impossible-factor-multiplicity.md](M-marginal-cavity-sentinel-loses-impossible-factor-multiplicity.md). The dense forward pass divides and then normalizes [packages/treetime/src/partition/marginal/shared/pass.rs#L431-L432](../../packages/treetime/src/partition/marginal/shared/pass.rs#L431-L432).

v0's preorder floors the parent profile at `TINY_NUMBER` and divides in log space and multiplies back in probability space [packages/legacy/treetime/treetime/treeanc.py#L880-L917](../../packages/legacy/treetime/treetime/treeanc.py#L880-L917). The two floors act on different operands.

## Floor of structural zeros

When the message from a child has an exact zero (a state is impossible given the subtree evidence), plain division gives NaN for a zero numerator and infinity for a positive numerator, so the floor replaces the divisor with `f64::MIN_POSITIVE` (about 2.2e-308). The claimed support change is not established: an exact-zero numerator divided by `f64::MIN_POSITIVE` remains zero, while a positive numerator over an exact-zero divisor indicates a different, inconsistent-message case. The numerator and divisor states must be reproduced together before a failure mechanism can be assigned.

## Plain probability space

Division by near-zero probabilities can amplify rounding errors at positions where a child gives near-zero likelihood to some states. Two facts limit the concern:

- The backward pass already combines child messages in log space (`fn normalize_sites_from_log()` in the dense pass [packages/treetime/src/partition/marginal/shared/pass.rs#L211](../../packages/treetime/src/partition/marginal/shared/pass.rs#L211), `softmax_with_log_norm_inplace()` in the sparse pass), which removes the polytomy underflow mode that a public v0 report describes [[issue](https://github.com/neherlab/treetime/issues/39)]; the maintainer named log-space message accumulation as the remedy [[comment](https://github.com/neherlab/treetime/issues/39#issuecomment-383567696)]
- The parent profile contains the child message as a factor. The floor applies to zero and positive subnormal divisors

## Impact

No output change is shown. The effect on support and precision depends on the joint numerator and divisor values.

## Investigation required

- Reproduce exact-zero and subnormal divisor cases with their corresponding posterior numerators
- Derive the cavity-message limit for each reachable zero pattern
- Compare the dense forward profiles with a log-space recomputation on a large polytomy and on extreme branch lengths
- Compare the dense and v0 paths, and the sparse direct products, against an independent analytical case

## Readiness

No correction is ready until the reachable zero patterns and the intended cavity-message semantics are established.

## Related issues

- [M-marginal-cavity-sentinel-loses-impossible-factor-multiplicity.md](M-marginal-cavity-sentinel-loses-impossible-factor-multiplicity.md)
