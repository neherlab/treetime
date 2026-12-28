# Marginal cavity sentinel loses impossible-factor multiplicity

> [!IMPORTANT]
> **Decision required.** The correction changes the inference representation and needs approval: recompute the cavity aggregate without the selected child (O1), or store the finite aggregate plus a count of impossible factors (O2). See "Options".

Marginal inference represents an impossible aggregate with a scalar $-\infty$ sentinel. When multiple independent factors are impossible, removing one child can turn the aggregate into a finite neutral value even though another impossible factor remains.

`fn forward_log_lh_remove_child()` returns `LogLh::ZERO` whenever both the aggregate and the removed child are `LogLh::IMPOSSIBLE` [packages/treetime/src/partition/marginal/shared/normalize.rs#L33-L39](../../packages/treetime/src/partition/marginal/shared/normalize.rs#L33-L39). The scalar aggregate contains no count of other impossible factors. The dense forward pass ([packages/treetime/src/partition/marginal/shared/pass.rs#L431](../../packages/treetime/src/partition/marginal/shared/pass.rs#L431)) calls it.

The sparse forward pass no longer calls it. It forms messages towards children as direct products, except at polytomies of four or more children, where it divides each child out of a log-space product of all messages ([forward.rs](../../packages/treetime/src/partition/marginal/sparse/forward.rs)). There, dividing out a message of zero likelihood is an error. Within rows, a zero probability enters as the finite `LOG_ZERO` = -1e4, so division cancels it, but a state with a zero factor survives if the other factors favour it by more than 1e4 nats at the site ([message.rs](../../packages/treetime/src/partition/marginal/sparse/message.rs)). Option O2 per state, a count of zero factors alongside the finite log product, would make both exact.

> [!IMPORTANT]
> **Investigation required.** Check whether a real input can produce an impossible child message and another impossible factor in the parent aggregate. No reproduction on real input is known.

## Counterexample

Let child factors $a$ and $b$ both contribute $-\infty$. Their combined log contribution is $-\infty$. A cavity operation that cancels only $a$ cannot infer whether $b$ remains from the scalar total, so it can incorrectly return zero.

## Options

- O1. Recompute the cavity aggregate while excluding the selected child. This directly preserves factor identity.
- O2. Store the finite aggregate plus the count of impossible factors. Removal decrements the count and remains impossible while the count is positive.

Recommendation: O2 if the multiplicity-aware representation can be made explicit and shared by the dense and the sparse code; O1 is the independent oracle for validation. The choice changes the inference representation and requires approval before implementation.

## Related issues

- [M-marginal-normalize-neg-infinity-masks-total.md](M-marginal-normalize-neg-infinity-masks-total.md)

## Proposed implementation plan

The locations above are current. The plan forks at the open decision.

1. Regression test first, in `packages/treetime/src/partition/marginal/shared/__tests__/test_marginal_shared.rs`: a node with two impossible child factors and one finite factor; removing one impossible child must stay `LogLh::IMPOSSIBLE` (oracle: hand calculation, the product of the remaining factors contains a zero). The existing case `matching_neg_infinity_cancels` of `test_marginal_shared_forward_log_lh_remove_child_non_finite` asserts the single-factor cancel and stays valid only under O2 with count one
2. O1: in the dense forward pass (`packages/treetime/src/partition/marginal/shared/pass.rs#L431`), compute the cavity log likelihood as the sum of the other children's message log likelihoods plus the parent's incoming message, and delete `fn forward_log_lh_remove_child()`
3. O2: replace the scalar `LogLh` of the node aggregate with a type that holds the finite sum and the count of impossible factors, built where the backward pass combines child messages; `fn forward_log_lh_remove_child()` decrements the count and returns `IMPOSSIBLE` while it stays positive. Use this type in the dense pass, and per state in the log-space products of the sparse pass
4. Under O2, add a property test on random factor lists with random impossible entries: removal of any factor equals the recomputation without it (oracle: O1 recomputation)
5. Validate with `just lint-rs` and `just test-rs`; the marginal golden masters against v0 must not change
