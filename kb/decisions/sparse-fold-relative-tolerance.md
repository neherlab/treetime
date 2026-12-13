# Sparse messages fold a site by its relative distance to the shared profile

The sparse marginal passes store a site explicitly only where its profile differs from the shared profile of its state. Since `d73d05717`, `fn combine_messages()` ([packages/treetime/src/partition/marginal/sparse/message.rs](../../packages/treetime/src/partition/marginal/sparse/message.rs)) folds a site into the shared profile of its state when every entry $p_i$ of the site's profile and $q_i$ of the shared profile satisfy

$$\left|\ln\frac{\max(p_i, 0) + f}{\max(q_i, 0) + f}\right| \le \tau, \qquad \tau = 10^{-3}\ (\texttt{FOLD\_RELATIVE\_TOL}),\quad f = 10^{-12}\ (\texttt{FOLD\_FLOOR}).$$

The same rule applies in the backward pass, in the forward pass, and in `fn combine_keyed()` of the subtree attachment. The floor keeps rounding noise in probabilities near zero from counting as a difference and guards against small negative values. The mixture grouping in [packages/treetime/src/partition/marginal/mixture/sparse.rs](../../packages/treetime/src/partition/marginal/mixture/sparse.rs) keeps its own absolute tolerance of $10^{-4}$.

## Replaced rule

The previous rule folded a site once its top state exceeded $1 - \epsilon$ and all incoming messages agreed with its state, or when its profile equalled the shared profile bit for bit; $\epsilon$ was $10^{-4}$ in the forward pass (`POSTERIOR_FOLD_EPS`) and $10^{-15}$ in the backward pass (`LIKELIHOOD_FOLD_EPS`). The forward pass derives the message to each child by dividing the posterior by the child's message (`fn compute_msg_to_child()` in [packages/treetime/src/partition/marginal/sparse/forward.rs](../../packages/treetime/src/partition/marginal/sparse/forward.rs)). Where the child subtree resolves a site, the posterior is resolved even when the rest of the tree supports another state, so the absolute test folded the site and the division returned the outside message of a typical site. On `lassa/L/200`, at one site the rest of the tree gave the other state 3.1e-2 and the folded message 2.0e-3.

A relative error survives the division by the child message, so the relative rule keeps such sites, wherever the fold is applied.

## Evidence

**Subtree attachment.** The attachment of a subtree taken from another reconstruction (`fn attachment_log_lh()`, since replaced by the scores of the regraft walk, [kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md)) against a full recomputation of the regrafted tree, 10 random prune-and-regraft moves per dataset, non-uniform GTR. Largest attachment error and largest error of the regrafted tree's log-likelihood against $\tau = 10^{-8}$:

| Fold | `rsv/a/1000` | `dengue/500` | `lassa/L/200` |
| --- | --- | --- | --- |
| Absolute, $10^{-4}$ (replaced) | 0.055 / – | 15.4 / – | 55.7 / – |
| $\tau = 10^{-8}$ | 4.7e-8 / 0 | 1.8e-8 / 0 | 5.0e-8 / 0 |
| $\tau = 10^{-6}$ | 4.5e-8 / 7e-8 | 5.7e-7 / 1.2e-7 | 9.6e-7 / 4.9e-6 |
| $\tau = 10^{-4}$ | 2.6e-8 / 1.7e-7 | 1.3e-5 / 3.0e-5 | 8.4e-5 / 7.9e-4 |
| $\tau = 10^{-3}$ | 1.0e-6 / 8.8e-6 | 7.4e-4 / 9.9e-4 | 2.0e-3 / 8.9e-3 |
| $\tau = 10^{-2}$ | 6.3e-5 / 8.4e-5 | 0.012 / 0.014 | 0.040 / 0.036 |

**`optimize`**, reference tree, `--keep-root`, 6 threads, time, peak memory and final log-likelihood:

| Fold | `lassa/L/200` | `dengue/500` | `sc2/2844` | `mpox/clade-ii/500` |
| --- | --- | --- | --- | --- |
| Absolute, $10^{-4}$ | 1.80 s, 260 MB, −246460.232 | 1.33 s, 225 MB, −174934.94 | 7.7 s, 1.02 GB, −134599.11 | 15.7 s, 2.05 GB, −283048.07 |
| $\tau = 10^{-3}$ | 1.63 s, 293 MB, −246460.230 | 0.93 s, 236 MB, −174932.65 | 6.2 s, 1.03 GB, −134568.04 | 10.0 s, 1.63 GB, −283047.01 |

Every $\tau$ from $10^{-8}$ to $10^{-2}$ reaches the same optimum on these datasets. Smaller $\tau$ keeps more sites explicit: at $10^{-8}$, `sc2/2844` needs 1.45 GB.

**Branch lengths against dense.** `optimize` on `flu/h3n2/500` with a fixed topology, sparse against dense over 917 edges: the replaced rule differs by up to 3.4e-4 (398 edges above 1e-7), the relative rule by at most 2.4e-10. The below-root cases of `test_root_polytomy_sparse_matches_dense`, which failed with the replaced rule, pass.

## Accuracy

Sparse log-likelihoods are exact only up to the fold. For one site with likelihood $\ell = \sum_i a_i b_i$, where $a$ is folded with relative error $\delta_i$, $|\delta_i| \le \tau$, normalization gives $\sum_i a_i \delta_i = 0$, so the relative change $\sum_i a_i b_i \delta_i / \ell$ vanishes where $b$ is flat, stays near $\tau$ times the minor-state mass where $b$ agrees with $a$, and reaches $\tau$ only where $b$ favours a state that $a$ considers minor. The tests bound the error of a sparse log-likelihood by $\tau$ times the number of variable columns (`fn sparse_log_lh_accuracy()` in [packages/treetime/src/test_utils/marginal.rs](../../packages/treetime/src/test_utils/marginal.rs)). This bound does not count repeated folds along a path. The measured errors stay far below it: 8.9e-3 against about 7 on `lassa/L/200`, and 1e-9 to 1e-3 against about 1e-2 on the small test trees.

With saturated branches, profiles approach the equilibrium and the signal of a site falls below $\tau$. At branch lengths 1000 times those of `test_reconstruct_aa_gives_a_named_model_the_same_mutations_at_every_branch_length_scale`, the root state of two columns flips. Such branches leave no information at the root, and the test compares scales 1 and 100.

A folded site reads the shared profile and the parsimony state of its node. The rule no longer checks that the shared profile resolves to that state; a site folds only when it is within $\tau$ of the shared profile, so its most likely state differs from the parsimony state only where the shared profile does, as for every implicit site.

## Partial groups

The same tolerance decides whether a group of unlisted sites is stored as a partial group of a message or with the default profiles ([kb/algo/ancestral.md](../algo/ancestral.md), "Partial groups"): a group, whether its sites lack data in some children or it is carried up from a child's message, folds when its profile is within $\tau$ of the default profile of every state with sites in it. Its own product still enters the log-likelihood, so the likelihood at the node stays exact and the stored profile carries the error of the fold. Only the groups of a node's own backward message are kept in its posterior whatever their profile, for the division of the forward pass. Folding groups by a rule that ignores the profile, such as the number of children with data, moved the log-likelihood of `sc2/2844` by about 30 nats with the branch lengths unchanged ([kb/reports/2026-12-13-sparse-partial-groups-missing-data.md](../reports/2026-12-13-sparse-partial-groups-missing-data.md)).

## Alternatives

- **Smaller $\tau$**: $10^{-6}$ costs about 25% more memory than $10^{-3}$ on `sc2/2844` for errors in the range of 1e-6
- **Separate tolerances** for the backward pass ($10^{-12}$, exact likelihood) and the forward pass ($10^{-3}$): keeps the likelihood exact but needs a tolerance parameter in `fn combine_messages()`, and the branch-length objective still carries the forward error
- **Exact bitwise rule** below the root (commit `7b4e0ba78`, not landed): doubled the run time of a production mpox build
- **Class-keyed shared profiles** ([kb/proposals/sparse-shared-profiles-for-sites-without-data.md](../proposals/sparse-shared-profiles-for-sites-without-data.md)): exact without a tolerance, not implemented

## Related

- [kb/issues/N-sparse-root-polytomy-keeps-more-contribution-entries.md](../issues/N-sparse-root-polytomy-keeps-more-contribution-entries.md)
- [kb/decisions/ancestral-marginal-sparse-parsimony-chain.md](ancestral-marginal-sparse-parsimony-chain.md)
