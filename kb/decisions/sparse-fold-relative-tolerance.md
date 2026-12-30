# When sparse sites share a probability profile

**Rule:** Share a probability profile only if every state differs by at most `1e-8` in probability. A zero matches only zero. Rows of products kept in log space must also pass `1e-3` on the absolute log ratio. The probability rows had that relative limit too until 2026-12-30; see [Dropping the relative limit](#dropping-the-relative-limit-for-probability-rows). The absolute limit was `1e-12`, then `1e-9`; see [Absolute limit](#absolute-limit).

In [message.rs](../../packages/treetime/src/partition/marginal/sparse/message.rs), `combine_messages()` replaces a site's profile $p$ with its shared profile $q$ when each pair is zero or both values are positive and satisfy

$$|p_i-q_i| \le 10^{-8}.$$

For log rows it requires $|\ln p_i - \ln q_i| \le \tau = 10^{-3}$ as well. `FoldTolerance` in [partition.rs](../../packages/treetime/src/partition/marginal/sparse/partition.rs) holds both limits, `absolute` and `log_relative`, and applies to both marginal passes. `FoldTolerance::EXACT` turns folding off; tests use it to compare sparse with dense exactly. The Fitch state selects the row. Its most probable state can differ from that key.

**Trade-off:** On a synthetic tree, both limits together took 0.38 s and 64 MiB. A strict log ratio of `1e-12` took 0.93 s and 156 MiB. Both gave the same internal letters. The limits apply to one replacement, not the final tree.

## Why both limits matter

**Common states:** The `1e-3` log ratio alone changed a 21-letter protein result to all `M`. Rerooting also changed a log-likelihood by 2.73e-6. The absolute limit prevents both changes in these examples.

**Rare states:** a message towards a child is the product of the messages from the parent and the other children ([forward.rs](../../packages/treetime/src/partition/marginal/sparse/forward.rs)). At polytomies of four or more children, it divides the child's message out of the product of all messages, in log space. Rare states of a row can carry the evidence of a sibling, so a floor or a purely absolute comparison can hide it. The earlier design divided the parent posterior by the child's contribution; the experiments below come from that design.

- **Experimental rule (`21ba4d1`):** compare $\left|\ln((p_i+f)/(q_i+f))\right|$ with $10^{-3}$, where $f=10^{-12}$. This hides differences near $10^{-15}$. On `(A:1e-5,B:1e-5,C:1e-5,D:0.1)` with D missing at one site, sharing the row that includes D changes the log odds of C versus A sent to tip A from -25.84 (dense) to -29.72. Both log-ratio limits without a floor matched dense in this example. See `test_missing_sibling_outside_odds`
- **Earlier absolute rule:** share bit-identical rows or require agreement of incoming labels and a peak above $1-\epsilon$. Forward `POSTERIOR_FOLD_EPS` was $10^{-4}$, backward `LIKELIHOOD_FOLD_EPS` was $10^{-15}$. One child could dominate the peak. On `lassa/L/200` the outside evidence for another state fell from 3.1e-2 to 2.0e-3 at one site

## Accuracy

For one replacement, fixed tree and model, let $\ell=\sum_i p_i b_i>0$ with outside factors $b_i\ge0$. Multiply $e^{-\tau}p_i\le q_i\le e^\tau p_i$ by $b_i$ and sum:

$$e^{-\tau}\ell \le \sum_i q_i b_i \le e^{\tau}\ell.$$

In exact arithmetic the log-likelihood changes by at most $\tau$, or zero for normalized profiles and constant $b_i$. The absolute limit also bounds the change of $\ell$ by $10^{-9}\sum_i b_i$. Multiple branches can replace the same site. These bounds do not cover fitted lengths, topology or dates, and no bound covers arbitrary datasets: the measurements below and the tests are the evidence.

## Partial groups

- Share the default row only if every state with sites in the group passes the comparison. Groups can come from missing children or a child's own groups. The actual product still contributes to the local log-likelihood
- A message towards a child keeps the child's tables as separate groups only where the child has no data, for their counts and likelihood; elsewhere a group whose rows equal the default folds. Equal products can have different factors, for example beside a missing sibling, so groups follow the factors of the product, not its values
- Grouping by child count alone moved the fixed-tree log-likelihood by about 30 nats on `sc2/2844`. See [kb/algo/ancestral.md](../algo/ancestral.md)

## Absolute limit

In December 2026 the absolute limit rose from `1e-12` to `1e-9`, with the relative limit at `1e-3`. In clonal data most explicit rows differ from the shared row of their state by far less than `1e-9`, but only in states far from the peak, which the relative limit alone keeps.

<details><summary>Sweep of the absolute limit, <code>ancestral</code>, sparse</summary>

Release build of the redesigned sparse passes, 4 threads, one host. Rows count explicit sites in messages towards children; log-likelihood errors are against exact folding; spread is the largest difference between node log-likelihoods, zero in exact arithmetic.

| `lassa/L/500` | Rows towards children | Posterior rows | Seconds | Peak MiB | Log-likelihood error | Spread |
| --- | --: | --: | --: | --: | --: | --: |
| exact | 3.37M | 1.28M | 4.66 | 540 | - | 1e-7 |
| `1e-12` | 2.55M | 758k | 3.08 | 367 | 3e-8 | 2e-8 |
| `1e-9` | 2.19M | 623k | 2.49 | 321 | 3e-6 | 2e-6 |
| `1e-6` | 1.96M | 589k | 2.26 | 297 | 1e-3 | 3.5e-4 |
| `1e-4` or none | 1.95M | 588k | 2.25 | 295 | 3e-4 | 2.8e-3 |

- `rsv/a/500` at `1e-9`: rows towards children 367k to 298k, 0.61 s to 0.55 s, 105 to 94 MiB, spread 2e-6
- `flu/h3n2/500` at `1e-9`: rows 30k to 22k, spread 1e-6
- `mpox/clade-ii/500`: unchanged; its rows differ by more than the relative limit
- Above `1e-6` the relative limit binds. At `1e-9`, a relative limit of `1e-2` folds 1% to 6% more rows and triples the spread
- Reconstructed sequences match exact folding on all four datasets at every setting

</details>

## Dropping the relative limit for probability rows

On 2026-12-30 the relative limit was dropped for probability rows and the absolute limit set to `1e-8`. Log rows keep both limits. Without the relative limit for probability rows, the SPR refinement made the same moves on ebola_362, rsv_a_1000, ncov_500 and mpox_500, with the search 30 % to 55 % faster and peak memory 18 % to 46 % lower: [fold-tolerance report](../reports/2026-12-29-fold-tolerance-spr.md), [review fixes](../reports/2026-12-30-spr-review-fixes.md#folding-and-merging-on-absolute-tolerance). Dropping the relative limit for log rows as well was faster still but is not safe: a division can recover a state that the absolute limit folded away.

The relative limit had protected the odds of rare states. Under the new rule, odds between states below `1e-8` follow the shared row. On `(A:1e-5,B:1e-5,C:1e-5,D:0.1)` with D missing at one site, the log odds of C versus A sent to tip A become −30.13 instead of the dense −26.24. The probability of C is about `4e-12` in both, so the likelihood moves by at most `1e-8` times the outside factor. `test_missing_sibling_outside_odds` checks the exact odds under exact folding and the probabilities to `1e-8` under the default.

Folding the messages towards children after propagating them along the child's edge, with a relative limit on the propagated rows, folded 12% to 37% more rows at `1e-4` but spread node log-likelihoods by up to 2.3e-3 on Lassa, and its error grows when branch optimization shortens the edge. It was not adopted.

**Tests:** `test_prop_marginal_dense_sparse_simulated_agree_on_likelihood` compares exact folding with dense to a relative `1e-13`. `..._with_default_folding` requires default folding to stay within the absolute limit times the number of sites of dense in log-likelihood on simulated alignments of 300 to 1500 sites. `test_prop_marginal_dense_sparse_gap_free_consistency` uses the same budget on random trees. These budgets check small cases; they are not a guarantee for arbitrary datasets.

## Evidence

<details><summary>Speed and accuracy on a synthetic tree</summary>

| Log ratio | Absolute limit | Additive floor | Seconds | Peak MiB | Changed calls vs strict | Log-likelihood difference vs dense |
| --------- | -------------: | -------------: | ------: | -------: | ----------------------: | ---------------------------------: |
| `1e-3`    |        `1e-12` |              0 |   0.380 |       64 |                       0 |                            1.67e-8 |
| `1e-3`    |        `1e-14` |              0 |   0.460 |       80 |                       0 |                            1.89e-8 |
| `1e-12`   |           none |              0 |   0.930 |      156 |                       0 |                            2.27e-8 |
| `1e-8`    |           none |              0 |   0.580 |       96 |                       0 |                            1.92e-8 |
| `1e-3`    |           none |              0 |   0.375 |       61 |                      32 |                            9.72e-6 |
| `1e-3`    |           none |        `1e-12` |   0.360 |       61 |                      32 |                            9.72e-6 |

**Accuracy:** Of 4,190,208 internal letters, 32 differed at `1e-3` without an absolute limit, with or without a floor. At two sites the leading states switched places (probability gap 5.57e-8). Descendants inherited the other 30 differences.

**Method:** Median of six alternating release runs for the two absolute limits and ten for the other rows of `ancestral`, one thread, Newick only. Balanced tree, 1,024 tips, 4,096 sites, 128-site missing runs, lengths 0.001, JC69 rate 1. Separate runs compared internal FASTA and the initial `optimize` score at fixed lengths.

The experimental build (`21ba4d1`) took 0.370 s and 57 MiB. The table varies the sharing rule on the same code. The strict baseline is `1e-12` with no floor. Results depend on tree shape and missing data.

</details>

In earlier runs without an absolute limit, at $10^{-8}$, `optimize` used 10% to 35% less memory than at $10^{-12}$, with log-likelihood differences up to 3.6e-8. At $10^{-3}$ the difference reached 2.8e-3 on `dengue/500`, above 1e-6. The tolerance applies to one comparison, not to the total error.

<details><summary>Time, memory and final log-likelihood by tolerance</summary>

Reference tree, `optimize --keep-root`, 6 threads, release builds on one shared host. Each cell gives the shortest of 2 to 4 runs, peak memory and log-likelihood difference from $10^{-12}$. Times varied by about 30%.

| Fold | `lassa/L/200` | `dengue/500` | `sc2/2844` | `mpox/clade-ii/500` |
| --- | --- | --- | --- | --- |
| $\tau = 10^{-3}$, floor $10^{-12}$ (`21ba4d1`) | 3.2 s, 207 MiB, 1.0e-3 | 0.8 s, 135 MiB, 2.8e-3 | 4.5 s, 196 MiB, 3.9e-7 | 3.6 s, 210 MiB, 4.3e-9 |
| $\tau = 10^{-3}$ | 4.3 s, 210 MiB, 1.0e-3 | 1.2 s, 139 MiB, 2.8e-3 | 9.9 s, 592 MiB, 8.2e-7 | 4.1 s, 210 MiB, 4.5e-9 |
| $\tau = 10^{-8}$ | 6.5 s, 269 MiB, 3.6e-8 | 1.8 s, 225 MiB, 3.4e-9 | 9.3 s, 683 MiB, 2e-10 | 5.5 s, 267 MiB, 3.4e-10 |
| $\tau = 10^{-12}$ | 6.0 s, 300 MiB | 1.8 s, 285 MiB | 10.3 s, 797 MiB | 6.9 s, 408 MiB |

Short branches on `sc2/2844` push minor probabilities far below the floor. At $10^{-3}$, removing the floor raised peak memory from 196 to 592 MiB in the table. A separate note reported 562 MiB.

> [!IMPORTANT]
> **Investigation required.** Check the peak memory record for this run to resolve the difference between 592 and 562 MiB.

</details>

<details><summary>Attachment, branch lengths and reconstruction checks</summary>

Ten random subtree moves per dataset, nonuniform GTR, subtree from a separate reconstruction. Each cell gives the largest attachment error versus recomputing the moved tree, then the largest moved-tree log-likelihood difference versus $10^{-8}$.

| Fold | `rsv/a/1000` | `dengue/500` | `lassa/L/200` |
| --- | --- | --- | --- |
| Absolute, $10^{-4}$ (replaced) | 0.055 / - | 15.4 / - | 55.7 / - |
| $\tau = 10^{-8}$ | 4.7e-8 / 0 | 1.8e-8 / 0 | 5.0e-8 / 0 |
| $\tau = 10^{-6}$ | 4.5e-8 / 7e-8 | 5.7e-7 / 1.2e-7 | 9.6e-7 / 4.9e-6 |
| $\tau = 10^{-4}$ | 2.6e-8 / 1.7e-7 | 1.3e-5 / 3.0e-5 | 8.4e-5 / 7.9e-4 |
| $\tau = 10^{-3}$ | 1.0e-6 / 8.8e-6 | 7.4e-4 / 9.9e-4 | 2.0e-3 / 8.9e-3 |
| $\tau = 10^{-2}$ | 6.3e-5 / 8.4e-5 | 0.012 / 0.014 | 0.040 / 0.036 |

- `flu/h3n2/500`, fixed topology, 917 edges: maximum sparse versus dense length difference 3.4e-4 with the absolute rule (398 above 1e-7), 2.4e-10 with the relative rule. The below-root cases of `test_root_polytomy_sparse_matches_dense` now pass
- Log-likelihood tolerances: `test_prop_marginal_dense_sparse_gap_free_consistency` used a relative 1e-14 on random trees until the relative limit was dropped; `test_prop_marginal_dense_sparse_simulated_agree_on_likelihood` uses 1e-13 on simulated alignments with exact folding
- Saturation brings profiles toward equilibrium. Sites outside tolerance stay explicit. `test_reconstruct_aa_gives_a_named_model_the_same_mutations_at_every_branch_length_scale` gives the same mutations at original and 1000-fold lengths

</details>

## Alternatives

- Separate tolerances could keep the backward likelihood exact but would add a parameter and leave forward error in the branch objective
- Bitwise equality below the root (`7b4e0ba78`, unmerged) doubled one production run. For exact sharing, count repeated inputs and range boundaries per node. Compare time, memory, rare-state odds, calls, likelihoods, branch lengths and dates on identical inputs. See [kb/proposals/sparse-shared-profiles-for-sites-without-data.md](../proposals/sparse-shared-profiles-for-sites-without-data.md)

See [kb/issues/N-sparse-root-polytomy-keeps-more-contribution-entries.md](../issues/N-sparse-root-polytomy-keeps-more-contribution-entries.md) and [ancestral-marginal-sparse-parsimony-chain.md](ancestral-marginal-sparse-parsimony-chain.md).
