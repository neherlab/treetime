# Profiled mutation costs and reusable hypervariable partitions

**Implementation plan, 2027-01-01.** Start from `sparse-spr` at `06c311e97`. Use `parsimony-profile-ml` commits `fd14d3f01` and `0ab843760` as experimental references. Port the useful parts in independently testable changes. The prototype report is `kb/reports/2027-01-01-parsimony-profile-ml-and-partitioned-scoring.md` at `0ab843760`. All implementation links below refer to files already present on the base branch.

> **Status (2027-01-02):** **Implemented and integrated.** All steps (0–6) were implemented on `profiled-parsimony` through `82ac392be`, validated in [2027-01-01-profiled-parsimony-clean-implementation-and-validation.md](../reports/2027-01-01-profiled-parsimony-clean-implementation-and-validation.md), and integrated into `sparse-spr` (keeping the uniform builder default; full Sankoff refresh omitted after guarded Fitch proved sufficient).

## Intended outcome

Build a better starting topology with one cheap additive score over the mutation-annotated tree (MAT). Let the existing partition machinery own the hypervariable class as a **real, disjoint partition**. Give the builder, likelihood SPR, branch and model fitting, ancestral reconstruction, homoplasy analysis and time inference the same column membership. Preserve that membership when the tree or fitted parameters change and make it portable across invocations.

The builder estimates integer mutation costs once. Only the ordinary marginal pipeline computes sequence likelihoods, transition probabilities, posteriors and optimized lengths. A standalone build can finish without a marginal pass. The native placement loop must remain proportional to sparse edits and the work of its existing search. It must never construct profiles, evaluate matrix exponentials, expand missing spans into point queries or fit branches per target.

## Why these parts first

The prototype measured the following single-threaded fixed-topology gains over its uniform control. The counts need correction in [step 0](#0-establish-a-correct-reference) before these numbers guide defaults.

| Comparison | SC2 10k | Mpox 10k |
|---|---:|---:|
| Directed tie-breaking | +658 | +1,055 |
| Directed profiled score, including the weighted refresh configuration | +988 | +1,083 |
| Profiled build time vs uniform | 43.7 vs 15.6 s | 57.6 vs 25.4 s |

The second row changes several things at once. Isolate the branch cost and ancestral refresh. On SC2 5100 the codon-directed run without rerooting went from −296,421.5 to −296,646.4 under all-site codon GTR when adaptive outliers were enabled, while its masked score improved from −263,818.9 to −263,411.1. That is a reason to test the **same heterogeneous model downstream**. It does not establish which topology is more accurate. On the simulated artifact fixture the corresponding false-positive split count fell from 22 to 14. Initial minimum-deviation rooting helped on Lassa and dengue. Test rooting separately from outlier detection.

## Ownership and execution order

| Owner | Responsibility | Reuse |
|---|---|---|
| General partition code | Resolve base layouts, refine ownership from hit counts, validate and freeze final plans, assign sharing and rate policy | [resolve](../../packages/treetime/src/partition/resolve.rs), [assembly](../../packages/treetime/src/partition/assembly.rs), [share](../../packages/treetime/src/partition/share.rs), [split](../../packages/treetime/src/partition/split.rs) |
| Shared command input | Carry plans and encoded samples through the tree round trip, report diagnostics, read and write frozen layouts | [sequence inputs](../../packages/app-commands/src/commands/shared/sequence_inputs.rs), [built tree](../../packages/app-commands/src/commands/shared/built_tree.rs), [model document](../../packages/treetime/src/gtr/model_document.rs) |
| Fitch and rate estimation | Count observed substitutions and exposures, estimate directed or reversible relative rates once | [Fitch counts](../../packages/treetime/src/partition/fitch/gtr_inference.rs), [MutationCounts and infer_gtr_group](../../packages/treetime/src/gtr/infer_gtr/common.rs) |
| Native builder | Supply seed tree and sparse edits, compile rates to costs, rank and verify local changes | [pipeline](../../packages/treetime/src/build/pipeline.rs), [MAT](../../packages/treetime/src/build/mat.rs), [placement](../../packages/treetime/src/build/placement.rs) |
| Existing likelihood code | Construct partitions, estimate allowed parameters, optimize, score and reconstruct sequences on the frozen layouts | [partition creation](../../packages/treetime/src/partition/create.rs), [optimizer](../../packages/treetime/src/optimize/run_loop.rs), [SPR rounds](../../packages/treetime/src/partition/marginal/sparse/rounds.rs) |

Use three distinct inputs to the same finalization step.

1. **Native build.** Determine alignment lengths and resolve static base plans. Encode samples once in original column order. Perform the existing unweighted placement, optionally reroot, then run the existing initial Fitch refresh and rebase queries. Count site hits on this seed MAT. Finalize the layout, compute costs from the same seed and run refinement. Return the frozen plans with the result.
2. **Supplied tree.** Resolve static plans and, only when discovery is requested, obtain one Fitch reconstruction on the supplied topology. Accumulate hits in original alignment coordinates. Finalize before creating marginal partitions. Reuse a compatible reconstruction if available. Rebuild partition-local observations if membership changed. No native build is required.
3. **Frozen input.** Validate and use the supplied final layout immediately. Skip discovery even when the topology differs. A model document also supplies fixed parameters according to its existing semantics. A layout-only input permits fresh inference.

For all routes, fitting or a new topology may change rates and state assignments. Neither can silently change site ownership. Explicit rediscovery starts a new run. A run without the new options must retain the current uniform builder and ordinary partition behavior. Start with one nucleotide alignment and one tree for automatic discovery. Keep existing multi-alignment, segment graph, NJ and external builder paths working. Support explicit frozen layouts wherever existing partition inputs allow them. Reject unsupported automatic combinations before expensive work and identify the unsupported option.

## 0. Establish a correct reference

*Completed at `82ac392be`.*

In the experimental `build/weights.rs::collect_partition_mutation_counts`, the enter loop applies every child's substitutions before the queued leave operations execute. Sibling state exposures can contaminate each other. On root AA with two children changing different A sites to C, each edge of length 0.5, the expected exposures are A = 1.5 and C = 0.5. The current order gives 1 and 1. Reversing siblings with different destinations should also leave the result invariant.

Fix the experimental reference or recreate its modes against a verified counter in the benchmark harness. Use the actual `06c311e97` uniform build as a paired control. Archive the seed topology, root, ordered tip IDs, gap handling, alignment and annotation checksums, seed and settings. Include uniform, tie-only and profiled ablations in tests without copying the experimental thread-local mode switches into production.

## 1. Resolve static partitions once and keep the observations sparse

*Completed at `82ac392be`.* · [Related issue](../issues/M-build-native-partitioned-placement.md) · [Earlier fixed-layout proposal](partitioned-native-tree-building.md)

Factor graph-independent planning out of `SequenceInputs::read_partitions`. Reuse [resolve_items](../../packages/app-commands/src/commands/shared/partition.rs), `resolve_rules`, `CodingView`, the existing reading-frame logic and document validation. Pass resolved plans into the core builder from both standalone and integrated entry points. The prototype passes a coding view from its benchmark but its ordinary builder wrapper supplies none. Add command-level tests that would catch this.

The earlier proposal resolves fixed assignments before encoding. Retain that requirement for the base rules. For empirical discovery, keep one original-coordinate reference, one sparse query per sample and sorted edge edits in alignment order. Derive a compact column-to-partition lookup from validated layouts. Updating that lookup after discovery must not repack the samples. Do not assume four base groups or an eight-bit partition number. Keep a constant whole-alignment fast path.

The [current split](../../packages/treetime/src/partition/split.rs) shares encoded samples, but a subset of columns can force leaf decoding in `PartitionData::fitch`. Extend [compressed Fitch construction](../../packages/treetime/src/build/fitch_partition.rs) to consume a partition view. Project sparse changes by ownership and project missing or gap intervals with bounds into sorted layout columns. Handle variable columns and explicit local insertion letters directly. Never turn a long interval into successive explicit lookups. Apply terminal gap filling in biological coordinates once. Preserve biological indel runs through [assembly](../../packages/treetime/src/partition/assembly.rs), even when adjacent columns go to different partitions.

## 2. Add one empirical refinement to general partition planning

*Completed at `82ac392be` (discovery, membership, persistence, and layout handoff).*

Place detection and layout transformation under `partition/`. Keep the static rule resolver deterministic and independent of tree data. Add a second function taking validated plans, alignment lengths, eligible columns, per-site hit counts and discovery settings. Return ordinary final `PartitionPlan` values and diagnostics describing each selected site's original owner. The detector should have no dependency on MAT, the optimizer, CLI flags or a particular tree traversal.

### Hit counts and statistical rule

- Count one canonical substitution per distinct edge and original column on the seed tree. Include zero-hit eligible columns in the distribution. Ignore indels, unresolved events and entirely unobserved columns as evidence. Keep those columns in the partition layout. Define the same support filter for MAT and supplied-tree Fitch input and test the two on identical resolved events. Reuse the semantics of [branch counts](../../packages/treetime/src/homoplasy/site_branches.rs) without constructing a homoplasy report.
- Reproduce the prototype initially. Fit each base group separately using the lowest 98% of eligible hit counts, rounding the retained size down. Skip groups with fewer than ten eligible sites. Use the population variance. If the trimmed mean is zero, use the full mean and a Poisson null. A zero full mean selects nothing. Otherwise use a negative binomial when variance exceeds mean beyond numerical tolerance, and Poisson otherwise.
- Select hits at least max(3, ceil(3 × mean)) whose inclusive upper-tail probability is below 1/L, with L the original alignment length. Use tested survival functions or a certified error bound. Validate against an independent numerical reference, including extreme dispersion and ties. Avoid a fixed tail truncation. The threshold is a heuristic when parameters and trees come from the same data. Check calibration on independent null simulations.
- Record eligible counts, fitted means and dispersion, cutoffs and selected columns by base group. Never impose a fixed proportion. Treat high recurrence as a rate classification, not a claim that a site is erroneous.

### Build the final plans

1. Remove selected columns from their original owners and collect their sorted union into **one additional hypervariable partition per alignment**. Pool across compatible inferred base groups to retain power. Never pool across alignments. Do not mask, duplicate or reorder biological sites. Store the original group for diagnostics.
2. Keep names and relative order of surviving regular partitions. Give the derived partition a stable alignment-scoped name and a distinct origin. Reject name collisions. Recompute membership-dependent metadata, compact numbering and validate complete disjoint coverage with `AlignmentLayout::new`. Empty selection returns the original plans exactly. If an owner would become empty, retain that owner unchanged and report the skipped split.
3. Initially allow automatic pooling only for compatible inferred nucleotide models. Keep explicit fixed models and document assignments intact. Report conflicting requests for automatic discovery rather than silently replacing parameters. Keep custom share-group references bound to regular partition names. Revalidate groups after numbering and prevent accidental codon-based sharing for the pooled group.
4. The proposed starting policy gives the new partition its own inferred substitution model and an estimated relative rate under the existing [partition-rate policy](../../packages/treetime/src/partition/rate_rule.rs). Preserve explicit equal-rate settings and parameter-sharing choices. Normalize over final partition lengths. Evaluate shared exchangeabilities as a separate comparison for small classes. Use existing insufficient-data behavior and diagnostics. The discovery process must not change the model family implicitly.

For example, base columns [0,3,6], [1,4,7] and [2,5,8] with selected columns 3 and 8 become [0,6], [1,4,7], [2,5] and [3,8]. A deletion spanning columns 2 through 5 remains one biological event after assembly. All coordinates in this example are zero-based.

### Retain and replay the layout

Carry the resolved plans through `BuiltTree`, the [Newick round trip](../../packages/app-commands/src/commands/shared/built_tree.rs) and `TreeAndSources` into `SequenceInput`. Remap leaves by sample name. Never key the plan by transient graph IDs. Resolve final sharing before `SequenceInput::split`. Consumers must use the returned plans instead of resolving the original rules a second time.

For separate invocations, expose a layout-only export using existing named site rules and [site ranges](../../packages/treetime/src/partition/result.rs). Include alignment identity, length, coordinate convention and discovery provenance separately from the reusable assignments. Record a source fingerprint that detects changed column order and supports reordered tips. Validate identity and coverage on replay. Preserve regular membership and the derived group's sharing semantics. Reuse the ordinary parser where possible. A model document should still round-trip final ranges and fitted parameters. A plain Newick file alone cannot preserve site membership.

Expose discovery separately from the builder score. Support uniform construction with discovery for downstream fitting, and profiled construction on static partitions without discovery. Dry runs can report base plans and deferred discovery, never predicted site assignments. Include the actual finalized partition sizes, names, model source and discovery settings in run provenance.

## 3. Estimate rates once and compile a small cost table

*Completed at `82ac392be`.*

Use the pilot MAT with the final site mapping. Reuse [MutationCounts](../../packages/treetime/src/gtr/infer_gtr/common.rs) with the existing orientation nij[derived, ancestral]. Use the same estimated edge lengths as the builder, mutation count divided by whole-alignment length. Do not independently profile a branch length for every partition. Include invariant sites in root composition.

Prefer extracting the shared edge accounting from [Fitch inference](../../packages/treetime/src/partition/fitch/gtr_inference.rs). A MAT adapter can apply changes on entry and undo them before a sibling. An alternative for complete assigned MAT states uses a postorder sum of descendant branch lengths. Initialize each root composition times total tree length, then transfer exposure from ancestral to derived state for each mutation by the length strictly below the edge plus half its own length. This telescopes across reversions. Verify against explicit endpoint averages. Where missing coverage or inheritance changes the contributing domain, use the established accounting for that domain. Keep one verified production method.

For the reversible control use `infer_gtr_group` and existing sharing semantics. For directed costs estimate a small empirical rate table from the same counts. Start with the prototype's one pseudo-hit per destination and shrink sparse partition estimates toward the genome-wide directed shape with two pseudo-hits at the group's empirical scale. Normalize jointly by the length-weighted mean exit rate. Document these as builder heuristics. Do not modify the reversible GTR representation, write directed penalties into a model document or silently substitute directed rates after an inference error.

The builder sees only a validated site lookup, substitution penalties and a branch-cost table. For an edge with m changes among L columns use the working cost

$$
C(e)=B(m)+\sum_{(p,a,b)\in S_e} w_{g(p),a,b},\quad
f(m)=-m\log(m/L)-(L-m)\log(1-m/L).
$$

With r the smallest off-diagonal negative log rate, set w to the negative log rate minus r and form B from the increments of f plus r. Take zero times log zero as zero. Match the prototype's 10,000 integer units per nat, clamp negative increments to zero, require nonincreasing increments and a nonnegative linear continuation if the table is capped. Check finite rates, conversion and score overflow. Preserve B(0) = 0. These operations define a mutation cost approximation. Only independent marginal evaluation establishes the likelihood gain.

Freeze costs for a refinement epoch. No inferred model, no changes, zero refinement rounds or unavailable pilot evidence must have explicit behavior. In the absence of evidence keep the uniform path. Record the active policy. Do not let score comparisons or converged-neighbourhood caches cross a change in cost table or layout.

## 4. Use one objective in native search and tree edits

*Completed at `82ac392be`.*

Keep pass 1 unchanged. Add an opt-in profiled objective to [native parsimony parameters](../../packages/treetime/src/build/params.rs) and provenance. Preserve NJ and existing presets. Use one ordered pair (integer objective, mutation count), with ordinary parsimony as the uniform objective. Keep tie-only and intermediate policies as benchmark controls.

- **Placement.** Extend the current [DFS](../../packages/treetime/src/build/placement.rs) with a signed penalty delta alongside mismatch count. At a split with s shared changes out of m, add B(s) + B(m−s) − B(m) once. The original directed terms cancel only for changes retained with the same direction. Respect ambiguous allowed states and missing observations. Apply stable target preference after comparing scores.
- **Pruning.** Reuse the depth and site sketch lower bounds on remaining mismatches. Apply monotone B to that bound. Other terms can be dropped only when provably nonnegative. Prune strictly above a valid upper bound to preserve ties. A second count of regular mismatches is an optional tightening if high-rate sites make the first bound weak. Verify it separately before enabling it.
- **Edits.** Share the affected-edge calculation across [insertion](../../packages/treetime/src/build/insert.rs), [SPR](../../packages/treetime/src/build/spr.rs) and [rebuild](../../packages/treetime/src/build/rebuild.rs). Include joined edges after suppression, split target, pendant and child edges changed by restating the moved node or rebuild boundary. Rank proposals cheaply, then verify the actual change on the affected edges. A locally best attachment need not be the best complete edit. Accept only a strict improvement of the pair. Restore rejected edits exactly.
- **Refresh.** Initially use existing Fitch reconstruction. Compare a proposed refresh against the same frozen score before adoption, including query rebasing and reference changes. Keep the current uniform behavior untouched. Stop on no improvement and retain the best state. Measure more aggressive stopping rules separately.
- **Handoff.** Pass the tree, existing initial branch lengths, encoded observations and final plans to ordinary inference. Keep the builder cost out of marginal acceptance, reported likelihood and convergence. Do not instantiate a sparse marginal pass inside builder search.

## 5. Isolate rooting and ancestral-state refinement

*Completed at `82ac392be` (guarded Fitch + min-dev rooting integrated; full Sankoff omitted as unnecessary).*

Reuse [date-free rerooting](../../packages/treetime/src/reroot/date_free.rs) with mutation-count lengths before the initial Fitch refresh. Rebuild edge edits in the new orientation and rebase queries. Test root placement independently on shallow and deep trees. Document the returned root and preserve explicit user rooting instructions.

On identical seeds and frozen costs compare guarded Fitch, informed choices within Fitch ties, weighted reconstruction on touched neighbourhoods and the prototype's full Sankoff refresh. Keep a single search and vary only refresh. The prototype optimizes a linearized edge cost per site. Recheck the nonlinear global cost before adoption. If full Sankoff provides a repeatable additional benefit at matched time, place the shared recurrence beside [Fitch passes](../../packages/treetime/src/partition/fitch/passes.rs), with sparse observations and bounded memory. Otherwise leave it in the experiment.

## 6. Validate and decide what ships

*Completed at `82ac392be` — see [2027-01-01-profiled-parsimony-clean-implementation-and-validation.md](../reports/2027-01-01-profiled-parsimony-clean-implementation-and-validation.md).*

Run release builds with one thread, paired seeds 1, 2 and 3 and an initial five-minute cap per process. Use the [previous scaling comparison](../reports/2026-12-31-parsimony-builder-scaling-and-cmaple-comparison.md) and the corrected prototype as references. Record build and rescore commands, input identity, settings, machine load, wall time, peak RSS, visited nodes, accepted edits by parsimony change and elapsed time to each likelihood checkpoint. Report incomplete runs separately.

| Question | Paired comparison | Evidence |
|---|---|---|
| What improves placement? | Uniform, tie-only, directed costs without branch curvature, profiled costs, reversible control | Same seed tree, static layout and refresh policy. Recompute the whole objective after edits on small trees. |
| Does discovery improve topology? | Build with and without the extra class. Score every topology under the same frozen baseline layout and separately under one common refined layout | Fixed topology, common fitting rules, all-site and independently masked likelihoods, known-tree split accuracy. Keep branch contraction and root conventions consistent. |
| Does sharing the class downstream help? | Cross builder use on/off with analysis use on/off in the harness | Fix discovery once per seed. Compare topology rankings within each scoring model. Measure held-out fit and recovery on known trees. |
| What does the user gain? | Native build, ordinary fitting and production local-first likelihood SPR from each start, plus CMAPLE trees rescored identically | Quality vs elapsed time and memory through 1k, 2k, 5k and 10k SC2 and mpox. Include Lassa and dengue, variable coverage, artifact-free nulls and multiple simulated artifact levels. |

First target at least 80% of the corrected prototype's improvement over paired uniform runs on both 10k outbreak datasets, where the reference gain is positive. Report the underlying scores and runtime even when the target is missed. Compare incremental gains against implementation size and downstream cost. No default change follows automatically from a favorable builder score. Choose defaults only after validating end-to-end quality, null behavior and performance.
