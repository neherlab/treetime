# Sparse cavity-profile compression lacks an error contract

## Summary

The sparse forward pass stores the explicit rows of messages towards children even when their MAP state matches the shared row and their probability is near $1$. Compressing those profiles could improve representation density. A threshold on the MAP probability gives no bound on the likelihood error: a counterexample below changes a log-likelihood by 14 nats. The full criterion for lossless sharing is not established.

## Details

`fn msg_to_child()` in [`packages/treetime/src/partition/marginal/sparse/forward.rs`](../../packages/treetime/src/partition/marginal/sparse/forward.rs) multiplies the messages from the parent and the other children at the parent and folds rows by the [fold rule](../decisions/sparse-fold-relative-tolerance.md), whose relative limit applies to every state and so keeps the rare-state ratios that a MAP threshold would lose. The evidence below comes from the earlier design, which divided the parent posterior by the child's message; the counterexample does not depend on how the message is formed.

Let $\varepsilon$ denote a proposed probability threshold. A near-deterministic profile can retain nonzero probability outside its MAP state, so it is not identical to a fixed row. Demoting it under an $\varepsilon$ threshold discards that probability and can change the likelihood evaluation. The current explicit representation preserves the complete normalized profile.

## Evidence

All numbers below come from one probe run at commit `1ae952278`, JC69, and were not repeated.

### Share of compressible profiles

Explicit cavity profiles whose probability for the stored state exceeds $1 - 10^{-6}$, $1 - 10^{-9}$, and $1 - 10^{-12}$, and the profiles that equal the fixed row of their state numerically, with the threshold fold of the forward pass:

| Dataset   | Explicit cavity profiles | Above $1 - 10^{-6}$ | Above $1 - 10^{-9}$ | Above $1 - 10^{-12}$ | Equal to the fixed row |
| --------- | -----------------------: | ------------------: | ------------------: | -------------------: | ---------------------: |
| `Flu20`   |                    1,849 |         897 (48.5%) |          21 (1.14%) |                    0 |                    350 |
| `Zika20`  |                    2,356 |       1,800 (76.4%) |         558 (23.7%) |          239 (10.1%) |                    510 |
| `Ebola20` |                   40,618 |      40,244 (99.1%) |      19,600 (48.3%) |       10,064 (24.8%) |                 24,237 |
| `RsvA20`  |                   56,973 |      22,601 (39.7%) |         318 (0.56%) |                    0 |                 16,083 |

With the forward pass folding only bit-equal profiles (the exact posterior of [kb/reports/sparse-posterior-threshold.md](../reports/sparse-posterior-threshold.md)), the cutoff $1 - 10^{-6}$ selects 1,435, 6,038, 68,197, and 35,826 profiles. Their cavities and coefficients differ from dense by at most 3.4e-21 and 5.2e-16. Replacing them by the fixed row raises the largest coefficient difference against dense to 8.73e-7.

### Counterexample to a threshold

Seven-tip JC69 star with five `A` tips and two `C` tips at branch length 0.0027. The cavity of one `C` tip, with that tip removed, gives `A` the probability 0.9999999999993402, above every threshold of the table. The cavity probability of `C` is 6.58e-13 in the explicit row and 5.34e-19 in the fixed row of `A`, a ratio of $\ln(6.58 \cdot 10^{-13} / 5.34 \cdot 10^{-19}) = 14.02$ nats. The edge log-likelihood of that tip:

| Branch length |         Dense | Sparse, explicit row | Sparse, fixed row |
| ------------: | ------------: | -------------------: | ----------------: |
|             0 |    -28.048866 |           -28.048866 |        -42.073299 |
|          1e-9 |    -21.819905 |           -21.819905 |        -21.821878 |
|        0.0027 | -7.0149152539 |        -7.0149152539 |     -7.0149152546 |

More `A` tips shrink both tails without forcing their ratio to one, so no MAP cutoff bounds the error.

> [!IMPORTANT]
> **Investigation required.** A lossless criterion for sharing storage with a fixed row is not established. Candidate: a row may reference the fixed vector only when all normalized components equal it bit for bit, and the representation keeps the site key, state, missingness, scales, counts, and evaluation order, because removing the site key could suppress a later candidate or count a site twice where the child or a Fitch substitution still makes it explicit. This argument is not traced through the code. Evidence to collect: trace every consumer of `msg_to_child.variable`, including the transition counts ([packages/treetime/src/partition/marginal/sparse/transition_counts.rs#L35-L48](../../packages/treetime/src/partition/marginal/sparse/transition_counts.rs#L35-L48)), through `visit_edge_profiles()` (`packages/treetime/src/partition/marginal/sparse/edge_profiles.rs#L16-L48`), and check that a site removed from it is neither lost nor counted twice.

The class-keyed shared profiles of [kb/proposals/sparse-shared-profiles-for-sites-without-data.md](../proposals/sparse-shared-profiles-for-sites-without-data.md) describe a sharing mechanism for outside messages without a tolerance.

A lossy threshold needs explicit approval before implementation.
