# Adaptive candidate discovery for marginal likelihood SPR

> Proposal, 2027-01-01. Baseline `profiled-parsimony` at `d7d6c3b12`. Experimental settings below are starting points. Production defaults stay unchanged during the investigation.
>
> **Status (2027-01-02):** **Evaluated on experimental branch `adaptive-lh-spr` (`8e674f047`, `85f1a37ec`), not merged into `sparse-spr`.** Steps 1–3 and 6 were completed and documented in the [corrected evaluation report](../reports/2027-01-02-adaptive-likelihood-spr-discovery.md). Steps 4–5 (directional mutation bounds and outer-search budgets) are **deferred** per the Step 3 decision gate. Production `sparse-spr` retains the existing count-based local search (`radius = 10`, `slack = 0`, `shortlist = 3`); a count-only / divergence-gated candidate floor remains a separate follow-up investigation.

## Question

Can we recover more likelihood gain per second by borrowing the native builder’s mutation costs and subtree bounds? Test two independent ideas. First, rank nearby alternatives using the fitted substitution process. Second, allow a cheap walk to follow promising paths beyond ten edges without scanning the whole tree for every prune.

The [builder validation](../reports/2027-01-01-profiled-parsimony-clean-implementation-and-validation.md) suggests mutation type and partition can matter for topology. It does not measure their value as an LH filter. The [SPR measurements](../reports/2026-12-29-spr-rounds.md) motivate measuring the cost of reaching candidates as well as the number scored. A single distant target may require more message products than several local ones.

## Baseline and scope

- The [native builder](../../packages/treetime/src/build/placement.rs) traverses from the root after detaching a subtree. It bounds the attachment score using mutation depth and a 512-bit site sketch. The winning attachment receives a separate child-restating correction. The bound applies to the attachment objective alone.
- In [optimize](../../packages/treetime/src/optimize/run_loop.rs), the [LH placement walk](../../packages/treetime/src/partition/marginal/sparse/placement.rs) starts at the home parent and travels in either direction. It excludes equivalent stays and keeps targets within zero mutations of the cheapest **alternative** across partitions, even when that alternative costs more than home. It ranks these by marginal LH at estimated lengths, shortlists three, merges equivalent endpoint attachments and uses the zero-arm shortcut.
- The [round schedule](../../packages/treetime/src/partition/marginal/sparse/rounds.rs) first considers all eligible prunes. Later rounds prioritize prune edges within two edges of touched nodes, with fallback. This distance of two selects **which subtrees to move**. The target radius of ten governs **where each can go**. Vary only the latter.
- Keep [batch selection and verification](../../packages/treetime/src/partition/marginal/sparse/rounds.rs), sibling equivalence, stay handling, ordinary message tolerances, the gain threshold of 0.001, and [sequence refitting](../../packages/treetime/src/optimize/run_loop.rs) fixed. Retain the current tree LH as the baseline. A fitted stay remains a diagnostic. No new ancestral reconstruction, model inference, partition discovery or CLI settings are needed.

Share the scalar cost and bound calculations. Keep each traversal and tree representation separate. The LH walk should produce a target set and predecessor links for `reaching()`. Only the union of required paths needs the temporary pruned messages. Mutation bounds can certify rejection under a specified mutation score. **They cannot certify that marginal likelihood would reject a move.**

## Work sequence

1. **Completed (experimental reference `85f1a37ec`):** Measure where likelihood SPR loses candidate moves — see [evaluation report](../reports/2027-01-02-adaptive-likelihood-spr-discovery.md#step-1--step-3b-loss-attribution-and-distance-distribution)
2. **Completed (experimental reference `85f1a37ec`):** Test partition-aware mutation costs at fixed SPR radius — see [evaluation report](../reports/2027-01-02-adaptive-likelihood-spr-discovery.md#step-2--step-3a-fixed-snapshot-filter-variants--slack-calibration-r--10)
3. **Completed (experimental reference `85f1a37ec`):** Calibrate slack and measure distant SPR opportunities — see [evaluation report](../reports/2027-01-02-adaptive-likelihood-spr-discovery.md#step-1--step-3b-loss-attribution-and-distance-distribution)
4. **Deferred:** Validate directional mutation bounds for likelihood SPR (omitted per Step 3 decision gate)
5. **Deferred:** Limit adaptive SPR exploration and likelihood path work (omitted per Step 3 decision gate)
6. **Completed (experimental reference `85f1a37ec`):** Compare adaptive and fixed likelihood SPR end to end — see [evaluation report](../reports/2027-01-02-adaptive-likelihood-spr-discovery.md#step-6-end-to-end-paired-optimize---spr-benchmarks)

Steps 1–3 can establish that a better local filter is sufficient. Pursue steps 4–5 only if broader discovery recovers useful additional gain. Step 6 also applies to a local-only result.

## 1. Locate the losses on fixed trees

Extend [test_rounds_data.rs](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_rounds_data.rs) alongside `measure_rounds_on_data` and `measure_fit_lift_on_data`. Its loader uses JC69. Add fixtures from a settled optimize pass carrying the graph, root, lengths, finalized columns, sharing, fitted per-partition models and current LH. Regenerate messages once and verify baseline target IDs, scores and gains against the production round before testing alternatives.

Use two reference levels.

1. On tiny trees enumerate every legal non-stay target in the remaining tree, disabling sibling deduplication, filtering, endpoint merging and shortlist limits. Fit all three arms to tight convergence, including endpoint starts. Check multiple starts and compare the applied tree at the same lengths with the [dense oracle](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_placement_dense.rs). Include a binary root, polytomies, reversions, zero edges, interleaved partitions, gaps, ambiguous tips and identical siblings. This exhausts target locations under the chosen fitter. It gives no guarantee of a global continuous optimum.
2. On real trees sample 64 prune edges per snapshot with a recorded seed, stratified by leaf/internal, degree and mutation load. Include initially unproductive prunes. Start with 16 for a timing pilot. Evaluate all targets through radius 20 on these prunes and through 40 or the whole tree on a smaller affordable subset. Label incomplete references by radius. Compare methods on the same domain, expanding the reference if a method reaches beyond it. Do not infer full-tree recall from a truncated search.

For each prune record the best tightly fitted gain remaining after each successive filter, then the gain achieved by the production fit. Attribute losses separately to radius, mutation filtering, shortlist, endpoint merging and fit shortcut. Treat equivalent placements as ties by realized gain. Keep the same current tree and outside lengths for every comparison.

Define g* as the best reference gain above the minimum gain, or zero. Define g(S) analogously over a surviving set S, using the same reference fits. Report **sum g(S) / sum g***, absolute missed gain, worst misses, and fraction of positive prunes retaining a target within 0.001 of the best. Mark a zero denominator as unavailable. Report unproductive prunes and their work separately. Weight strata by sampling fractions for tree-wide estimates. Per-prune gains overlap and cannot be summed as a prediction of batch gain.

## 2. Test the criterion at radius ten

Keep the existing walk and its `ParsimonySplit` for initial lengths. First collect a second score in parallel without changing which targets advance. Extract only the needed pure routines from [costs.rs](../../packages/treetime/src/build/costs.rs). Retain the builder's existing tests and ensure its results remain unchanged.

Freeze one table per model and layout epoch. Read the fitted instantaneous rate from ancestral state a to b for each partition, including its relative rate exactly once. Check matrix orientation against the transition derivative at zero and verify that changing time units consistently leaves normalized costs unchanged. Reuse the builder scale of 1024 integer units per nat, nonnegative penalties and monotone concave branch table. Track the model, rate and column mapping that produced the table. Rebuild it after refitting. Begin with fitted reversible models. The directed empirical builder estimator would be a separate ablation.

For a candidate on an edge carrying m changes, assign its mutations to upper and lower arms using local parsimony. Choose a deterministic endpoint on a three-state tie, or the cheaper endpoint under the frozen pendant penalty. Specify the tie rule once for both the explicit oracle and sparse implementation. Keep the original target substitutions on their respective arms. With k pendant mismatches and s changes on the upper arm, use

    C = B(k) + sum(pendant penalties) + B(s) + B(m-s) - B(m).

The target’s original substitution penalties cancel when its mutations are simply divided. Count each target event once, including a consistent assignment of events uninformative for the pruned subtree. No pendant evidence comes from child-no-data ranges. Keep detachment terms constant within a prune. Sum mutation counts across partitions before applying B to each physical arm. Verify nonnegative split costs after rounding. The proxy assumes a fixed local state assignment and ignores the rest of the likelihood response.

Use [PathStates](../../packages/treetime/src/partition/marginal/sparse/path_states.rs) and `cross_key` for incremental changes, preserving direction when crossing upward. Identify sites by partition and local column or a unique global offset. Preserve sparse missing and gap ranges. Never expand long ranges into runs of explicit sites. Walking an already explicit local insertion sequence is acceptable. For unsupported states, retain the ordinary candidate route and disable any uncertified bound.

| Variant | Mutation filter | Question |
|---|---|---|
| A | Current count, slack 0 | Production control |
| B | Profiled pendant alone | Do mutation type and partition help? |
| C | B plus edge split | Does branch curvature improve ranking? |
| D | Union of A and C, each relative to its own best alternative | Which gains are complementary? |
| E | Count with wider slack matched to D’s measured work | Would spending the same time on more count candidates suffice? |

Test exact sparse versus explicit proxy scores on every small-tree target, under both traversal directions. Include equal-rate, fast-partition and strongly asymmetric frequency fixtures. Compare membership before LH scoring and after the top three. A union protects the original set only before shortlisting. Measure displacement of good local fits. If necessary test reserving one slot for the best baseline candidate. Keep initial lengths unchanged throughout this comparison. Using fitted target lengths in the proxy itself is a later experiment requiring a new bound.

## 3. Calibrate slack and establish the value of distance

For each filter take the minimum over eligible alternatives, excluding stays. Try count slack 0, 1, 2 and profiled slack 0, 0.5, 1, 2, 4 approximate nats, converted once to integer units. These are proxy units. Calibrate against measured LH loss. First vary slack at radius ten, then hold the selected settings fixed and vary radius 5, 10, 20, 40. Use an exhaustive cheap walk only for reference samples.

Report additional gain and cost for distances 1–5, 6–10, 11–20, 21–40 and beyond. Also bin by cumulative mutations along the path. Include a long chain of mutation-free edges leading to a useful remote target and a short path entering a highly divergent clade. Compare starting from uniform and profiled trees separately.

Keep the radius-ten survivors under their own local thresholds during extension. A cheaper distant target must not silently evict them at the filtering stage. Compare this policy with recomputing a single minimum over the wider region. For distant-only discoveries record the extra distinct message edges, sites and fit time. Proceed with adaptive reach only if a wider search recovers material held-out gain that cannot be obtained by relaxing local slack at similar cost.

## 4. Build and verify directional bounds

Implement a test-only unpruned walk first. Then add depth alone, followed by the [builder sketch](../../packages/treetime/src/build/mat.rs) only if depth leaves substantial work. Compute both directions of each edge once per tree snapshot by postorder and preorder. For a step u to v summarize the entire region reached through v, including the crossed edge. Depth is the number of relevant changes on that edge plus the largest continuation depth excluding u. The sketch is their site union across the edge and all continuations. At wide nodes use the two largest depths and prefix/suffix unions or per-bit multiplicities to avoid quadratic sibling work. Rebuild after each accepted batch or topology/state change. Include index construction and peak scratch space in the timing.

Use the same effective events as the cost walk. Aggregate contributions from all partitions for a target before deciding to skip a direction. Today `Placements::costs` walks partitions separately and expects identical edge order. Initially drive a common traversal with per-partition sparse state, or produce a shared visit plan. Independent pruning in each partition can discard a good joint solution.

At u let q be the unavoidable mismatches to the pruned query at that node. Let D bound the changes on any path into the direction and H bound how many of the q mismatch sites can change anywhere along such a path. For the endpoint-split proxy above, each eliminated mismatch requires a change along that path, including on the candidate edge.

    r = min(q, D, H)
    k_min = q - r
    LB_count = k_min
    LB_profile = B(k_min)

Use H = q without a sketch. For the sketch, count intersecting occupied bits plus a conservative allowance for collisions among query mismatches. A raw population count can underestimate the number of resolvable sites. Extra sites in a region summary only weaken pruning. If missing data, a changed state source or ambiguity can remove a mismatch without a counted change, omit that mismatch from q or give the direction a zero bound until verified. Optionally add a proven minimum penalty for remaining ordinary mismatches, using max(0, q_ordinary - r). Drop the nonnegative split term in the bound.

Seed the incumbent with legal local alternatives. With none, the threshold is infinite. Prune only when the lower bound **strictly exceeds** the incumbent plus slack. For a union both active filters must exclude the direction. Refilter visited targets against the final minima. Keep the protected local set separately. Order pending directions by promising lower bounds with stable edge ties. Use an iterative traversal for long paths.

**Correctness gate.** On random and adversarial trees enumerate every descendant target of each directed step. Assert each bound is at most the true minimum proxy there. Require identical complete qualifying target sets with bounds on and off under the same radius, thresholds and tie handling, with budgets disabled. Exercise sketch collisions, saturation, masked sites, changing partitions, upward reversals, a pruned representative sibling and a root crossing. Run the ordinary dense placement and batch checks. Any discrepancy blocks that bound.

Measure avoided edges, sketch occupancy, work by degree and distance from root, bytes per edge and build time. A pair of 512-bit sketches alone costs 128 bytes per undirected edge. Use depth alone when sketches add no net benefit. The builder’s cutoff of 256 root mismatches needs independent calibration here.

## 5. Limit extended search work

Safe proxy bounds can still visit the entire tree, particularly across zero-change plateaus. Preserve radius ten as the local control and explore beyond it only under explicit additional budgets. Start with a hard outer radius of 40, then test removing it with budgets active. Try 64, 256 and 1024 additional mutation-edge visits per prune. Count incident edges inspected at large polytomies, including the work of queuing them. Generate frontier entries lazily so expanding a hub cannot bypass the cap.

Keep predecessor links and compute the incremental path each remote target would add to `reaching()`. Try caps of 8, 32 and 128 additional distinct message edges per prune. Traverse the resulting paths only. Instrument the initial score walk and the shortlisted row-gathering walk separately. Check the second walk stays within the selected path union. Compare selecting by proxy alone with preferring cheaper incremental paths on ties. Maintain a stable order and record every truncation. Never label an unvisited budget-limited region as rejected by a bound.

Compare local-only, larger fixed radius, depth-bounded, depth-plus-sketch and budgeted searches. Measure work on rejected prunes separately. Report median, p95 and maximum visits, hub products, number of distinct paths, candidate counts, shortlist displacements and realized gains. If propagation costs dominate, reduce the path budget before adding complexity to the bound. Test changing shortlist size only as a separate experiment after isolating discovery.

## 6. Decide what to keep

Use existing SC2 5100 and mpox samples for the pilot, Ebola for missingness, Lassa or dengue for divergence, and the artifact simulation for split recovery. Reserve ncov 10k, mpox 10k and independent simulation seeds for confirmation. Keep related subsamples in the same tuning or validation group when they overlap. Use uniform and profiled starting trees from the [validation report](../reports/2027-01-01-profiled-parsimony-clean-implementation-and-validation.md). Pair every comparison on the same starting tree, root, tip order, model, gap handling, frozen layout and seed. Evaluate alternative layouts in separate experiments.

- Start with one thread, one round and a five-minute pilot limit per run. Mark timeouts as censored. Use three paired seeds for confirmation and repeat clean timing runs three times. Keep profiling separate from wall-clock measurements. Use [sparse_primitives.py](../../dev/bench/sparse_primitives.py) for exclusive operation times.
- Save input checksums, commit, flags, effective settings, sampled prune IDs, model and layout, target-level traces, and a round table. Record preparation, mutation walk, message walk, fitting, selection, batch verification and refitting times, peak RSS, proposals, conflicts, retries, accepted moves, predicted and realized gain. Include zero-move rounds.
- Compare LH versus elapsed time and time to a common LH target through full optimization. Rescore final trees using identical standard tolerances and the same refitting policy. Report per-dataset and paired-seed differences, variability and worst regressions. Check true splits on simulated trees. Include both local-first rounds and fallback rounds.
- As provisional engineering targets, retain at least 99% of the baseline’s recovered reference gain per dataset and seek either a 10% reduction in median time to matched quality or recovery of 20% of previously missed reference gain at matched time. Report absolute gains when denominators are small. Check for reproducible final-LH or topology regressions even if aggregate targets pass. These are proposed decision criteria, not measured results.
- Prefer the simplest variant that meets the evidence threshold. If broader search adds little, retain only a useful local filter. If a wider fixed radius performs equally well, omit directional indexing. If no option improves the time–quality tradeoff, keep current behavior. Record results and remaining uncertainty in a KB report before proposing any default change.
