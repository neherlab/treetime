# Does folding keep sparse likelihood messages local?

Investigation plan, 2026-12-30. Starting revision `eb39639d5`, including exact merging of newly missing downward tables.

**If only a few sites change along a branch, how much information about remote changes must still cross it?** Measure whether the number of distinct likelihood profiles per message settles as the tree grows, and how much missing data changes the answer. The [companion plan on elementary operations](sparse-likelihood-primitives.md) studies the cost of processing a row. This investigation asks why the row is still present and how often it makes later products do more work.

Start with two measurements. Trace a single missing interval through a fixed tree with and without folding. Then compare the distribution of message sizes across increasing tree sizes while controlling for local changes. Keep the search algorithm fixed.

## Three quantities that can grow independently

| Quantity | What to count | What growth would mean |
|---|---|---|
| Evidence and coverage | Edge substitutions, indel events, changes in subtree missing ranges, distinct range endpoints, site-specific exceptions | The input to this operation has become more complex |
| Numerical information | Distinct normalized row sets per reference alphabet, deviations from the applicable shared profile, exceptional explicit rows | More differences in likelihood still matter at this point |
| Representation and work | Tables, intervals, explicit entries, index bytes, groups evaluated, rows normalized and downstream uses | The implementation may carry or recompute a distinction after it could have shared a profile |

Use all three. A single table can serve thousands of intervals. A thousand inputs can collapse to one output after a thousand normalizations. A single genuine difference can reach many branches. The [mpox census](../reports/2026-12-30-spr-stored-groups.md) found 21,916 identical newly missing tables at one node before exact merging. The [subsequent boundary measurements](sparse-downward-tables.md#stage-2-share-the-boundary-default-and-retain-exceptional-ranges) show why that observation alone says little about the lifetime of inherited evidence.

There is no assumption that every message can be bounded by the edits on its own edge. A short edge can transmit strong evidence from a distant clade. Look for excess growth after accounting for the local evidence, branch lengths, tree shape and coverage.

## Definitions and invariants

- A **distinction** is a difference from the row that would otherwise describe a position. For a candidate explicit site, compare to the applicable ranged row or default keyed by the same reference letter. For a newly formed ranged table, compare to the message default and separately to compatible nondefault tables. For inherited missing ranges, also compare to the propagated boundary source. A difference from the receiving default may be precisely the expected effect of propagation.
- Report three comparisons separately. Use bit identity, the [current fold criterion](../decisions/sparse-fold-relative-tolerance.md) and actual sharing by the implementation. Record both occupied-row and all-row comparisons. Tolerance matching is nontransitive. Count representatives against fixed exemplars in deterministic order and label this as an estimate. Never chain near matches.
- Record **numerical convergence** separately from **removal of a stored entry**. A group can remain solely to distinguish missing counts or child-side partners. Explicit rows can be required by edge pairing. Neither case establishes that a new probability vector is needed.
- **Ranges stay ranges.** Keep genuine range exceptions at every length. Never walk an interval through successive explicit positions, create temporary per-site labels or generate singleton intervals to handle an unsupported case. Use sorted range intersections and weighted counts, with genuine explicit exceptions excluded once. Apply the [interval-length regression](sparse-likelihood-primitives.md#ranges-must-stay-sparse) to diagnostics and prototypes. Dense site expansion belongs only in small independent correctness tests.
- Preserve every original normalization and its multiplicity. A profile that folds can still change the scalar likelihood. Keep the distinction between a subtree missing all evidence and a Fitch gap with evidence below it. Compare rows under the correct ancestral reference key through substitutions and deletions.

> [!NOTE]
> First results are in the [locality report](../reports/2026-12-30-sparse-message-locality.md). On a synthetic tree, distinctions from missing ranges end where other evidence joins a product at a node. Downward messages hold most of the redundancy, upward messages almost none. Most downward tables lie in the receiving child's missing ranges. Inherited tables follow T(d) applied to the boundary row. They match the row "many inherited copies from few boundary sources" in section 4.

## 1. Census at the point where a message is built

[Instrumentation issue](../issues/N-sparse-profile-census.md). Collect aggregates per directed edge, partition and message kind. Log detailed traces only for sampled cases. Keep a separate uninstrumented build for timing.

| Observation point | Record |
|---|---|
| [Backward pass](../../packages/treetime/src/partition/marginal/sparse/backward.rs) | Leaf calls, child coverage and its intersection, upward evidence omitted for missing subtrees |
| [Vertex inputs](../../packages/treetime/src/partition/marginal/sparse/vertex.rs), `candidate_sites` and `with_group_specs` | Origin of each split or candidate, including edge event, missing factor, inherited table, explicit row and layout-only split |
| [Message product](../../packages/treetime/src/partition/marginal/sparse/message.rs), `group_specs`, `counted_groups`, `combine_messages` | Spans, distinct factor selections, groups evaluated, row counts by letter, distance to default before folding, fold outcome and retained intervals |
| [Forward pass](../../packages/treetime/src/partition/marginal/sparse/forward.rs), `msg_to_child`, `list_child_sites`, `inherited_rows` | Newly missing versus inherited ranges, forced coverage, exact merges, explicit entries added for pairing and counts after listing |
| [SPR walk](../../packages/treetime/src/partition/marginal/sparse/placement.rs), `visit` and `fold_saturated` | Ordinary carried messages, full log products before and after interning and saturation, target divisions, terminal scores and row gathering |

Keep upward, downward-to-leaf and downward-to-internal summaries separate. Split observed and missing portions of downward messages. Report persistent messages once per pass and temporary products per visit. Separate numerical differences from layout requirements by recording both flags on each group. Multiple input causes may overlap. Count the output once and retain combined cause flags for analysis.

For each class, report median, p90, p99, maximum and total. Include zero-edit branches. Plot output rows against local substitutions and changed coverage boundaries, with separate panels by degree and direction. Also report total work weighted by actual consumer calls. A rare large message can dominate repeated calculations.

## 2. Follow an individual distinction through the tree

[Lifetime issue](../issues/N-sparse-profile-lifetime.md). Begin with paired runs on the same topology, effective lengths, model, reference and partition. Introduce one controlled change in the second run. Recompute the reconstruction consistently and record any changes to Fitch keys, masks or edge events. Separate runs in which the reconstruction itself changes from those with identical keys. Disable topology and length optimization during tracing.

| Intervention | Matched control | What it isolates |
|---|---|---|
| One tip substitution | Original residue | Persistence of an explicit deviation |
| One missing interval at a tip | Same observed sequence | Cost of a single loss of evidence |
| Same interval missing in an entire clade | Observed clade | Boundary creation, inherited relaxation and fan-out |
| Partially overlapping intervals in sibling clades | Same missing length with aligned boundaries | Splitting from different coverage patterns |
| Substitution followed by deletion, with an insertion control | Same path before the event | Reference keys and ancestral state recovery |

Follow the changed directed messages outward from the affected region. Use the union of the two sets of interval endpoints, overrides and genuine explicit events. Compare by position range and reference state with the same counts used for the likelihood. Table indices are local to a message and can change after sorting or merging. Never use them as identities across edges. Compare default vectors separately, since a default can move while the set of exceptional ranges is unchanged.

For each affected path record the first edge at which the numerical difference is within tolerance, the first actual fold, the last detectable difference, and any later reappearance. Measure both edge count and accumulated effective evolutionary distance per partition. Branches ending at tips, roots or a search radius before convergence are censored. Report them separately. At a split track each outgoing path. At a merge retain the affected interval union without double counting. For real inputs with overlapping causes, use sampled paired perturbations to establish causality.

Report two outcomes per intervention.

1. **Persistence.** Plot the fraction of paths retaining a numerical difference and the fraction retaining a separate entry by distance. Separate paths gaining new evidence from paths with no evidence. In a fully missing clade compare the propagated row with a single transition from its boundary as an independent check.
2. **Amplification.** Count affected directed messages, extra table and interval instances, explicit rows, product evaluations and retained bytes relative to the control. Report both positive additions and net differences. One distinction that crosses ten edges and one that fans out to ten children can have the same total cost but different remedies.

For SPR replay the same sampled prunes and targets against each representation. Score a fixed set even if the parsimony filter would choose differently. Record terminal and carried costs separately. A temporary log product can lose a distinction and recover it after division, so trace both sides of the division.

## 3. Test whether complexity settles with tree size

[Scaling issue](../issues/N-sparse-profile-scaling.md). Start with balanced binary trees and wide polytomies. Add ladder-like trees to separate path depth from tip count. Use 128, 512 and 2,048 tips initially, then extend where informative. Run at least three matched seeds.

- **Hold local conditions fixed.** Keep genome length, rate model, branch-length distribution, expected edits per edge and missing-run distribution fixed while increasing tree size. Compare matched internal edges by degree, local edit counts, coverage changes and distance to tips. Track root height and total divergence. Repeat with fixed tree height to separate size from evolutionary depth.
- **Vary missingness independently.** On the same complete simulated alignment compare full coverage, shared end truncations, independent missing runs and clade-correlated deletions. Match total missing fraction across masked cases. Separately vary the number of breakpoints at fixed missing length and the run length at fixed breakpoint count.
- **Check for a finite-genome ceiling.** Repeat selected cells with a longer genome while holding events per branch fixed. Report occupancy and the fraction of all positions made explicit. A plateau caused by exhausting available positions is poor evidence for locality.
- **Validate on real trees.** Start with seed 1 SC2 and mpox at 500, 1,000 and 2,000 tips from the [benchmark workflow](../reports/2026-12-30-spr-benchmark-rerun.md). Verify sample nesting before treating subsets as paired. Use RSV A and Ebola as contrasting controls. Compare a fitted marginal pass first, then a fixed first-round sample of prunes stratified by degree, coverage and depth. Keep one worker and the five-minute initial limit per run. Report unfinished samples and their coverage.

Use the [primitive benchmark protocol](sparse-likelihood-primitives.md#establish-a-reproducible-baseline). Run production folding, exact numerical matching on tractable cases, and a diagnostic that records opportunities without altering decisions. Keep the model, lengths and input order identical within comparisons. Exact matching can still merge identical profiles. Record which exact and saturation optimizations remain active.

Plot per-message distributions and per-branch work against tip count. Report paired changes within matched strata, including the worst vertices. For each doubling estimate the relative growth in median and upper-tail values. Total storage grows with the number of edges even when per-message complexity is stable. Treat a plateau as evidence only over the measured range. Separate a growing degree at the root from growth along ordinary low-degree branches.

## 4. Choose the intervention from the evidence

| Observed pattern | Next experiment |
|---|---|
| Many boundaries but few distinct vectors | Share immutable vectors independently of coverage and multiplicity. Preserve [edge pairing](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs). |
| Long delay between numerical convergence and removal | Identify the precise retention rule. Test folding during construction at the first safe point. |
| Most groups disappear immediately after expensive evaluation | Investigate [range refinement and missing factors](sparse-fold-missing-factors.md) before adding another output merge. |
| Many inherited copies from few boundary sources | Measure eager propagation against the [source and distance alternative](../issues/N-sparse-inherited-profile-distance.md). Keep exceptional boundary profiles. |
| Distinct values still matter far from the source | Check branch lengths, missingness and exposure to new evidence. Preserve the information until a validated error criterion permits sharing. |
| Stored size is stable but work per group grows | Return to the [primitive cost breakdown](../issues/N-sparse-product-cost-breakdown.md). |

For any proposed representation change compare per-letter counts, coverage, explicit positions, log normalizations, likelihoods, candidate rankings, fitted gains and fresh likelihoods after accepted moves. Include nonuniform frequencies, multiple partitions, underflow followed by division and parsimony ties. Use the [dense marginal](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_dense_oracle.rs) and [SPR](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_placement_dense.rs) oracles. Keep a separate measurement of construction overhead. A reduction in retained tables alone does not establish less work.

## First report

Produce a direction-specific census for the two 500-tip fixtures, paired traces for a single substitution and a single missing run, and a size series for complete versus independently masked binary trees. Include one plot each of complexity versus local edits, survival versus evolutionary distance and additional work per missing event. State which component grows, what evidence requires it and where the earliest safe opportunity to fold occurs. Use that result to select one representation experiment.
