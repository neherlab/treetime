# Tree building at scale and fixed counts during regrafting

Review of the [large runs](2026-12-19-large-scale-tree-building-benchmark.md) at `2da9d25ce` and the prototype at `5f7f4b5`. The calculations below are small analytical checks. No large run was repeated.

## Where to spend the next measurement

At 5,000 mpox samples the build took 44 s and the workflow with likelihood SPR took 3,006 s. At 10,000 ncov samples the corresponding times were 66 and 359 s. These differences include all additional optimisation. They do not isolate grouping. The large runs already used radius 2 and slack 1.

1. **Establish a reliable baseline.** For the mpox failure at `21ba4d1`, `profile_labels` calls `index` even on the first insertion because `or_insert(state)` precedes the comparison. No tie is required. Check why a restored position contains N. Where missing, it supplies no candidate label. Keep alphabet order among canonical labels and test N alone and both sibling orders with a canonical call. For the [ncov failure](../issues/H-optimize-regraft-sparse-edge-profile-pairing-underflows-at-scale.md), capture the two messages and edge observations at the failing subtraction. Compare each (position, parent state, child state, group pair) with the [expanded enumeration](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_group_profiles.rs). Check the entire range list against its first range, explicit exclusions and counts after collapse. The underflow alone does not identify which invariant failed. Clamping it would change the objective. The current label lookup prefers canonical states and keeps unknowns out of the canonical index. The count failure remains open. Both mechanisms matter with an approximate walk and a full final fit.
2. **Measure work per prune and per placement separately.** Follow the [proposal breakdown](../issues/N-optimize-regraft-walk-dominates-a-round.md), including time and allocations in `group_specs`, `counted_groups`, [explicit site gathering](../issues/N-build-regraft-walk-gathers-insertion-sites-anew.md) and arm fitting. Stratify by degree. Even radius one can visit order d² sibling pairs over d prunes at a star. Record visits, scored targets, distinct ranges, retained groups and optimised tables. Compare the pending shared schedule and bounded shortlist changes on identical trees before attributing savings. If gathering dominates, merge sorted positions first. If products dominate, measure reuse across prunes at the same polytomy, excluding both the prune and destination. Keep the [once-per-round refresh](../proposals/likelihood-spr-refinement.md) for now. A changed outside message can propagate off the path of a move.
3. **Profile the [native builder](../proposals/native-parsimony-tree-builder.md#performance) separately.** Its old 85 s rebuild measurement on 5,100 samples cannot explain today's 66 s total on 10,000. In [place_samples](../../packages/treetime/src/build/pipeline.rs), a stale placement overwrites the original before adding visits. Count both searches and time the serial retries. If placement dominates, test a tighter bound on recoverable mismatches with exhaustive tie checks. If rebuilds dominate, cache pseudo-leaf sets with invalidation for changes in descendant evidence and reference frame. The [Fitch row lifetime experiment](../proposals/sparse-reconstruction-output.md#phase-8-leaner-fitch-construction-from-an-alignment) targets memory in a different input path. RSS did not limit the large native runs.

## Which fixed counts suffice?

In Rust the multiplicity is `fixed.count`. It plays two roles. A branch needs the amount of evidence bearing on its length. A partial likelihood also needs the distribution of states at its endpoint. These can be separated for a provisional score.

For a locally constant column under a stationary reversible model, cut an edge. Its length matters only when observations remain on **both** sides. With one side empty, summing out that side leaves a factor independent of length. Equivalently, count the edge only in the minimal subtree connecting observations at this column. An inherited label or a stationary prior alone does not constitute an observation.

For short paths, with all observed letters equal to x and a rate matrix Q, the first-order log likelihood is

$$
\log \pi_x + Q_{xx} \sum_{e \text{ connecting observations}} t_e + O(T^2),
$$

where T is the summed connecting length. A single change on a connecting edge would make the observations disagree. The leading term therefore comes from no change. This approximation requires small total length or a separate check of concentration. Many short edges can have large total length.

Consequently, sum **jointly covered fixed counts by state and partition** times the corresponding exit rates. Exclude explicit columns once. For nearly certain endpoints one can also use the existing same-state transition term. With m observed differences the simple short-branch estimate is approximately m divided by the total effective exposure, including the appropriate contribution of variable columns. A scalar coverage multiplier assumes the missing stretch has representative composition and overlap.

For example, two sides each cover 500 of 1,000 columns. Their overlap can be 500 or zero. Multiplying the fractions predicts 250 in both cases. With one difference in 500 comparable sites the estimate changes from 0.002 to 0.004 under that denominator. With no overlap the edge is unidentifiable from those sites. The current outside carry supplies a profile even where a child lacks data. Track actual observation support separately when computing the intersection.

## A local alternative for the walk

Evaluate this screen alongside [KeyedSiteTable](../../packages/treetime/src/partition/marginal/sparse/attach.rs). Keep the current [outside carry](../proposals/sparse-missing-data-one-outside-carry.md) and [partial profiles](../proposals/sparse-shared-profiles-for-sites-without-data.md) available for comparison.

- For the moved subtree S, upper side U and lower side D, use the actual support after pruning. Sweep their three no-data range lists, excluding explicit sites. For each state and partition there are only four informative masks, SU, SD, UD and SUD. Each increments the exposure of its participating arms. With UD alone, splitting the target at constant total length changes nothing. With SU alone, moving the split can change the score. This distinction disappears with a single rescaled count.
- Compare against the same pruned backbone for every candidate. Include any change in connecting length **along the walk**. When S alone reaches into an otherwise empty clade, the path back to the first supported side becomes informative. Three arm counts alone miss that path. Accumulate its length penalty as the walk crosses edges using side support excluding S, or fall back to the existing score. Preserve likelihood offsets when combining messages.
- Survey the union of explicit profiles, observed reference disagreements, ambiguities and changes exposed by pruning, including the home placement. At those positions query the actual arm profiles, following an unsupported stretch to evidence and propagating back over its length. Include uncertainty even where labels agree. A fixed search radius cannot guarantee evidence. Use the existing grouped calculation for uncertain intervals or when the survey is expensive. Expanding every partially covered base would undo the benefit of ranges.
- A useful check is a single A observation at total path length t from the new sample under JC69. The predictive log odds for A over G are log((1+3 exp(-4t/3))/(1-exp(-4t/3))). At t = 0.001 and 0.01 these are 8.006 and 5.700. The same label and coverage conceal 2.306 log units of evidence. In contrast the log probability of matching changes by only 0.009. This is why disagreements deserve the extra work.

## Relation to folding and validation

[Additive folding](../proposals/sparse-fold-missing-factors.md) targets a real cost at a wide node. The measured root retained zero of 10,359 specs. Current [group_specs](../../packages/treetime/src/partition/marginal/sparse/message.rs) streams spans at degree 16 and above, still visiting boundaries. A test that first constructs each spec to decide whether it folds loses the intended saving. An alternative is to factor the product at x. The sum of log factors at x is exactly additive over children. The remaining term is log(1 + sum over other states of their product ratios to x). Bound that residual using children guaranteed present throughout a stretch and upper bounds for the other ratios. Fall back for weak support, zeros or conflicting states. Check profile fold tolerance separately. Closeness of normalised profiles alone gives no bound on their log scales. Dropping factors risks cumulative bias and merging after enumeration retains the sweep cost.

Run the experimental score in shadow mode on frozen walks before using it to prune. Compare scalar rescaling, joint exposure, and joint exposure with local surveys against the same full candidate set. Track home-relative gain errors, missed winners before and after the drop rule, optimised lengths, accepted moves, realised gains after refresh and final refitted likelihood. Include complementary and coincident masks, a long unsupported path, a sole informative child removed, a wide star, and diverse data. Measure time including fallback and unchanged marginal passes. Rescore home and shortlisted candidates with the current method before accepting moves. Rescoring cannot recover a discarded winner. Removal of stored groups would require a separate demonstration that local recomputation recovers the needed profiles and that final inference remains accurate.

## Local disagreement prototype

The [test-only screen](../../packages/treetime/src/partition/marginal/sparse/walk/local.rs) takes Fitch observations, models, branch lengths and a list of candidate edges. It scores home and the candidates without running a marginal pass. The [comparison tests](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_attach/tests/local.rs) supply the grouped walk's candidate edges to compare like with like. Reproduce with `./dev/docker/run just test-rs -E 'package(treetime) & test(test_local_)' --success-output immediate`.

### What the screen needs

- Each directed edge has one default likelihood vector per letter, explicit sites and ranges with no observations on that side. An internal direction intersects the missing ranges of its inputs after excluding the prune. Messages are built on demand from the leaves using an iterative stack. Directions unaffected by pruning can be reused across searches on the same tree. The other directions are cached for one prune.
- The same code works in both directions under reversible GTR. Propagate likelihoods towards the proposed split and apply the equilibrium prior there once. The screen reuses `combine_messages` with an empty list of specs. It never makes partial groups, looks up group membership for a stopping rule, divides out a child, or carries posterior profiles down empty subtrees.
- Compare conditional likelihoods given the pruned tree. For each column take the log of the dot product of the normalised prediction at the split with the propagated query likelihood. The backbone likelihood cancels at fixed lengths. The absolute normalisers of the shared messages are unused. Changing the backbone lengths would invalidate this cancellation.

### Empty stretches

The union of variable positions and reference changes promotes disagreements with the attachment label. An empty direction contributes ones. When just one input has observations at a listed site, follow it to the first informative fork or tip and propagate over the accumulated distance. This works on the upper, lower and query arms. Looking only below the target missed a case where the sister tip had data but the next clade above the home attachment was empty. With no observations left after pruning, the prediction is the equilibrium prior.

For matching columns, count supported query sites by letter after excluding the listed positions. If both target arms have observations, use the two default profiles. If only one does, follow those ranges through unary and binary nodes to the first fork with data on both sides. This avoids charging the same match penalty to every position in a long empty clade. Stop at a wider junction and use the shared profile there. These ranges are temporary. No table of combinations of missing children survives the placement.

The approximation is in the shared profile at an informative fork. Its actual uncertainty can differ when only part of a clade is covered. This also affects the implicit query profile. The tests below measure the resulting error empirically. They give no universal tolerance.

### Placement comparisons

These are the original results. For the same 32-tip case with the current sharing rule and a stricter tie threshold, see [kb/issues/M-sparse-local-screen-misses-regraft-candidates.md](../issues/M-sparse-local-screen-misses-regraft-candidates.md).

All scores precede arm optimisation. A placement within 0.00001 log units of the grouped maximum counts as a hit. The single-disagreement tests recover near and far gains against fresh reconstructions within that tolerance for both unknowns and gaps. A separate test starts from Fitch observations alone, removes the sole observed tip and checks the stationary prediction.

On five seven-tip fixtures the independent screen matched the winner in all 50 searches, including when home was excluded. The short tree divides the binary tree's branch lengths by 100.

| Fixture | Placements including home | Maximum absolute error in gain over home |
| --- | ---: | ---: |
| Complete | 92 | 4.8 x 10⁻¹⁴ |
| Scattered unknown runs | 92 | 0.4473 |
| Missing clade | 92 | 0.0612 |
| Missing clade, short branches | 92 | 0.0000055 |
| Polytomy with missing target | 85 | 0.3299 |

The larger synthetic fixture has 32 tips, 4,096 columns, branches of length 0.0005, 512-site shared gaps and 200-site individual unknown runs. Radius two gives 444 alternatives over 60 prunes. Loss is the grouped score of the best alternative minus the grouped score of the screen's first choice. Gain error measures each alternative relative to home, including poor candidates.

| Correction for empty paths | Best alternative | In top three | Maximum loss | Median absolute gain error | Maximum absolute gain error |
| --- | ---: | ---: | ---: | ---: | ---: |
| Listed sites on the two target arms | 56/60 | 60/60 | 0.401 | 0.0338 | 1.571 |
| Also follow matching ranges on one-sided targets | 56/60 | 60/60 | 0.401 | 0.000279 | 1.673 |
| Also follow listed sites on the query arm | 58/60 | 60/60 | 0.000107 | 0.000291 | 0.693 |

These results support screening followed by full evaluation of home and a shortlist. The two near ties cost little here, but a fixed gain threshold or a drop rule could still discard a useful move. The screen is separate from production. It has no length optimiser and cannot replace posterior reconstruction or the final fit. The [release benchmark](2026-12-21-sparse-screen-benchmark.md) identified repeated sibling multiplication as a bottleneck. [Sharing products](2026-12-21-sparse-screen-benchmark.md#shared-products-at-wide-nodes) removed the observed slowdown at wide roots. Exhaustive placement still visits quadratically many pairs.
