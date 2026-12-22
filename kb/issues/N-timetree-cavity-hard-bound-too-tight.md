# Cavity division cannot restore a hard bound the product already removed

The forward-pass cavity is computed as `parent_posterior / msg_to_parent`: `fn parent_without_child()` calls `distribution_division()` with the parent posterior and the message of the child ([packages/treetime/src/timetree/inference/forward_pass.rs#L490-L491](../../packages/treetime/src/timetree/inference/forward_pass.rs#L490-L491)). The posterior is the product of all the parent's factors, and the message is one of them, so `divide(f, g)` approximates the product of the remaining factors. On the hard sides this recovery is exact only when the divided-out child is not the sole factor with the tightest hard bound.

## Symptom and scope

When the divided-out child `g` alone held the tightest hard bound on a side, the parent product `f` stored only that child's bound; it never stored the next factor's (looser) bound. Dividing `f` by `g` is then a `0/0` cancellation at that edge, and the quotient can only keep `f`'s hard bound there -- the former child's bound -- rather than the looser bound the remaining factors actually imply. The cavity can therefore exclude support the rest of the tree still permits.

The missing support extends to the next hard bound on that side, if one exists.

> [!IMPORTANT]
> **Investigation required.** Compare node dates and posterior mass with a cavity built from the remaining factors to measure the effect.

## Root cause

Division operates on the aggregate posterior, which has already discarded the per-factor hard bounds during multiplication. A pure division cannot reconstruct information the product did not retain.

## Fix approach

Rebuild the cavity by multiplying all factors _except_ the selected child, instead of dividing the aggregate. That restores the exact hard support and avoids the `0/0` cancellation entirely.

The backward pass keeps the message of every child: `NodeBackward.to_parents` holds the message of each node to each of its parents ([packages/treetime/src/timetree/inference/result.rs#L31-L36](../../packages/treetime/src/timetree/inference/result.rs#L31-L36)). The "all but one" product also needs the date constraint of the parent and the message that the parent received from its own parent. The `Posterior` passed to children does not store that message; the forward pass multiplies it into the parent posterior and drops it ([packages/treetime/src/timetree/inference/forward_pass.rs#L448](../../packages/treetime/src/timetree/inference/forward_pass.rs#L448)).

This is a forward-pass structural change, out of scope for the division operator itself.

The forward tree scan hands the backward data of each node only to the forward step of that node ([packages/treetime/src/timetree/inference/forward_pass.rs#L60-L63](../../packages/treetime/src/timetree/inference/forward_pass.rs#L60-L63)). The forward step of a child therefore does not see the messages of its siblings, which the "all but one" product needs.

> [!IMPORTANT]
> **Decision required.** The exact cavity costs grid multiplications and memory that the division does not; v0 uses both approaches. Options:
>
> - **Keep the division**: no extra cost. The cavity can exclude valid support when only the removed child sets the tightest bound
> - **Rebuild the cavity from factors**: keep the message from the parent of each internal node, and multiply it with the date constraint and the messages of the other children. For a node with `k` children, each cavity costs `k` multiplications instead of one division; reusing prefix and suffix products of the child messages reduces this to about three multiplications per child
>
> Evidence: the division at [packages/treetime/src/timetree/inference/forward_pass.rs#L490](../../packages/treetime/src/timetree/inference/forward_pass.rs#L490); the stored child messages above; the v0 contract and the prototype test below

## Reference

- v0 defines division only for a numerator that contains the denominator (`packages/legacy/treetime/treetime/distribution.py` `Distribution.divide()`), so the cavity contract (dividend contains divisor) is the documented one. In [packages/legacy/treetime/treetime/clock_tree.py#L804-L821](../../packages/legacy/treetime/treetime/clock_tree.py#L804-L821), v0 multiplies sibling messages and the parent date constraint for fewer than five children. With five or more it divides the child product and has the same limitation. Both paths then include the message from above when present.
- The Python prototype `test_scripts/density_algebra.py` `test_dividing_out_the_boundary_factor_cannot_restore_support` demonstrates the limitation directly.
