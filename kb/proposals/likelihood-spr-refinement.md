# Likelihood SPR refinement on the implicit representation

## Goal

Refine a tree, built or given, by subtree prune-and-regraft moves that raise the sequence log-likelihood under a fixed substitution model, summed over partitions, without full node sequences: the root sequence, the Fitch substitutions of the edges and the sparse messages are the whole state. The search is judged by log-likelihood differences between trees under one model. Rate variation between sites enters through partitions, not rate categories.

## Proposed implementation (2026-12-27)

Start in sparse `optimize` on ordinary trees, including trees supplied by the user, multifurcations and multiple partitions. Keep the native builder's parsimony SPR independent. Leave segment graphs under the [existing fixed-topology restriction](../issues/M-optimize-segment-graphs-topology-fixed.md). Make likelihood refinement opt-in. The [placement scorer](../../packages/treetime/src/partition/marginal/sparse/placement.rs) and [read-only walk](../../packages/treetime/src/partition/marginal/sparse/placement/walk.rs) currently run only in tests.

**Prune virtually once per subtree.** Compute changes in evidence coverage once, walk outwards with one changed directional message and reversible Fitch edits, and compare all placements against the same detached forest. Only accepted edits affect other searches.

[Concise implementation plan](sparse-directional-edge-messages.md#implementation-plan)

### Decision before integration

**Pause after the stage 5 calibration to review [substitution likelihood through gaps](substitution-likelihood-through-gaps.md).** The [paired experiment](../reports/2026-12-28-spr-search.md#column-homology-experiment) found that changes in residue connectivity dominated the sampled gains. On mpox, treating gaps as missing reduced the summed fitted gain from 442.90 to 1.52. The two modes currently coexist in the measurement driver.

The component priors, junction gap masks and insertion origins below describe the independent-origin reference. Under column homology, propagation continues through reconstructed gaps. The same latent substitution model must score the fitted tree, walk, accepted edit and subsequent optimizer sweep. Keep biological indel histories available for annotation and optional event scoring in either case.

### Where it belongs in the loop

[The optimizer](../../packages/treetime/src/optimize/run_loop.rs) evaluates messages, fits lengths, damps, cleans up topology and updates partition rates. Messages from the start of the iteration can already be stale after the fit. Run a sweep on a freshly evaluated tree after at least one fit, initially when ordinary optimization would converge. Allow the sweep before returning on convergence. Skip on numerical failure, disabled topology changes or zero iterations. Respect a separate sweep limit and leave room for a final length fit.

Freeze substitution models and partition rates across the sweep. Fit one set of physical lengths across partitions. Rank moves by sequence likelihood alone. Indel histories determine which residues connect. When an insertion meets sequence, use its Fitch letters and the detached subtree’s fixed and variable profiles. No indel likelihood enters the score.

After a confirmed change, notify [topology history](../../packages/treetime/src/optimize/loop_history.rs), reset convergence comparisons across topologies, refit lengths and reevaluate. Its best iteration stores lengths and rates without a graph. Keep a separate reversible edit record until confirmation. A sweep with no improvement returns control to the existing stopping rule.

### A common likelihood budget

Cut off subtree $S$ and call the remaining tree $R$. Keep its old attachment vertex if it still branches. If the cut leaves a unary internal vertex, virtually suppress it, add lengths and compose its two histories. Save both original edges for undo and scoring the stay. Initially skip cuts requiring a root change. Forbid targets inside $S$ and duplicate representations of the stay.

Use $F=R\sqcup S$ as the common reference, with independent equilibrium priors on disconnected residue components. For any placement $q$, including the stay $o$, define

$$
B(q)=\ell_{\rm seq}(T_q)-\ell_{\rm seq}(F),\qquad
\Delta(q)=B(q)-B(o).
$$

Compute $B(o)$ once. A candidate must recover that amount before it improves the sequence score. There is no need to compute either whole-tree total for each target.

For a connected site on target edge $u\to v$ of length $t$, let $a$ be the outside row at $u$ with the prior included, $b$ the likelihood below $v$, and $s$ the likelihood below $S$. Write $P_{ij}(t)$ for parent-to-child probabilities in mathematical notation. At split lengths $x,y$ and pendant length $z$, the row contribution to $B(q)$ is

$$
\log\frac{\sum_j (a^\top P(x))_j (P(y)b)_j (P(z)s)_j}
{(a^\top P(t)b)(\pi^\top s)}.
$$

The denominator uses the unsplit edge even if $x+y$ is subsequently optimized. Apply the production [branch-length floor](../../packages/treetime/src/hacks/fix_branch_length.rs) separately to each sequence transition. Even when $x+y=t$, two clamped transitions can differ from the original. Sum row log ratios with their **pre-fold** multiplicities across partitions. The same incoming factors appear in numerator and denominator, so their arbitrary scales cancel. With symmetric messages use $a_i=\pi_i L_u(i)$ just once. The current [edge pairing](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs) already supplies the two endpoints for inherited rows, in the implementation's matrix convention.

- For a direct attachment at an existing vertex use its pruned posterior against $P(z)s$, divided by $\pi^\top s$. Score the original placement with its actual history and lengths. Recreating an old split by a heuristic can change both its gaps and its score.
- For gaps, evaluate the local graph of connected residues before and after joining. A gap breaks the connection. Integrate each separate component once against $\pi$, including any component that becomes independent on suppression or loses its former origin on attachment. An unknown supplies no direct evidence. If the only evidence is the independent subtree, the unchanged prior factor cancels. Never divide by an impossible baseline. Rebuild or decline an undefined comparison.
Use the row ratios for ranking and fixed-model rebuilds as the independent reference. Absolute cut totals are an additional diagnostic. To compare them across cuts, retain incoming log scales, weighted normalization increments and [origin integrals](../../packages/treetime/src/partition/marginal/sparse/backward.rs). A profile that folds back can still have a different scale. Search can proceed without maintaining these totals at every trial. Recompute the absolute likelihood when verifying an accepted move.

### The pruned walk

Visit tips and internal clades in reproducible order. Mark the stay explicitly, prefer it on ties and use stable edge order for remaining ties. Exclude targets inside the detached clade.

**Coverage after pruning.** With surviving gap histories fixed, removing evidence can change descendant coverage only on the path from the cut to the root. Start at the first surviving parent, recompute coverage from the remaining children and carry only changed intervals upwards. Stop when the coverage passed to the next parent agrees with the fitted tree. Store the changed intervals by node for this prune. Track true gaps and insertion origins separately. Suppressing a vertex can change component connectivity even when the same sites remain observed.

For an attachment that brings data to a missing child, [forward division](../../packages/treetime/src/partition/marginal/sparse/forward.rs) has no outside row on that child's domain. Find the nearest informative ancestor in the pruned tree. Propagate its pruned posterior to the parent end of the split using the surviving lengths. Stop at a gap or component root and use the independent prior where appropriate. An unchanged coverage mask alone cannot certify an unchanged posterior. Compare these rows with a separately rebuilt remaining tree, including cases where the informative ancestor changes after the cut.

**Directional messages.** Only the side containing the cut can have changed at a surviving edge. Towards the original root, rebuild the descendant product. Away from it, rebuild the outside product. Exclude the destination, replace the incoming factor from the previous step and borrow unchanged inputs. Use depth-first traversal with a neighbor cursor and one incoming message per active vertex. Reverse net Fitch edits on backtracking. Share untouched tables and ranges, bound scratch bytes per worker and discard scratch on rejection or cancellation.

Use fresh [sparse products](../../packages/treetime/src/partition/marginal/sparse/message.rs) by default. A binary vertex usually has two remaining inputs. Replacing a factor in a cached product, $m'=m\,f_{\rm new}/f_{\rm old}$, uses three and requires a safe divisor. Investigate replacement and shared aggregates at high degree, where fresh products for every sibling can cost degree squared. In the [32-sibling fixture](../issues/M-optimize-spr-pruned-walk.md#read-only-reference-walk), replacement reduced outgoing product inputs from 1,024 to 96. A single tiny divisor triggered fallback for all 32 siblings. Measure runtime, reciprocal storage and fallback frequency by frame and trial before choosing a degree threshold or implementing row-specific fallback. Use fresh products when support, masks, origins or references cannot be reconciled.

**Measure tree locality first.** Establish the cost of exhaustive walks within bounded neighborhoods using complete sparse messages. Compare both methods with folding enabled and disabled during fitting and traversal. Measure how many outgoing rows actually change, by row type and by the number of sites they represent. A changed default can cover many sites and still be cheap to recompute.

If row work dominates, test incremental propagation against that reference. Refine to common positions, factors and reference states. Include changed defaults, partial groups and the exceptions that depend on them. Stop a row only when it passes [both folding tests](../decisions/sparse-fold-relative-tolerance.md) and coverage, origins and multiplicities agree. Keep search radius, message accuracy and memory limits independent. A work limit can skip a candidate, never certify stale state as current.

### Candidate geometry and sparse scoring

Walk surviving edges in both directions. Accumulate net Fitch substitutions and indels relative to the detached root, inverting edits on upward steps and undoing them on return. Use [alignment-level composition](../../packages/treetime/src/partition/marginal/sparse/alignment_indels.rs) before splitting into partitions. Keep deletion letters, insertion letters and event boundaries. A masked residue can inherit a gap. Preserve gap transitions even when substitutions at unknown sites are omitted.

Separate candidate geometry, scoring and installation.

- **Parsimony** determines the proposed junction gap mask, compatible shared events, added cost and initial lengths from local endpoint differences. For residue ties favor the old parent. Share identical compatible indels on the common stem and keep distinct overlapping events separate. Skip ambiguous compositions and count them. Retain the stay and compare any slack filter with the exhaustive walk. The retired measurements below show why slack one cannot be assumed safe.
- **Likelihood** integrates over the junction residue. The proposed gap mask determines which factors connect. Score with the incoming messages and their existing references. No junction residue sequence or temporary count tree is needed.
- **Acceptance** materializes the winning junction's incident histories, verifies endpoint replay, event counts and component boundaries, then checks the score against the exact history to be installed. Preserve the original histories for the stay.

For $h$ target substitutions shared with $S$ and $p$ private to the target child, start at $x=t h/(h+p)$ and $y=t-x$. Use the midpoint without informative substitutions. Seed $z$ from private subtree differences over comparable sites, falling back to the old pendant length if uninformative. Represent a vertex placement by a zero split on one incident edge. Leave collapse to the optimizer sweep. Score these seeds cheaply, then optimize the three lengths for finalists with the same effort at the original location. Keep the exact unchanged stay as a lower bound. Compare the best move with the better of that stay and the refitted stay so a length improvement alone cannot justify changing topology. Prefer the stay on ties.

Refine all three messages and the denominator together using [Layout](../../packages/treetime/src/partition/marginal/sparse/layout.rs). On inherited sites both target messages use the target child's reference. Borrow its [FitchCounts](../../packages/treetime/src/partition/marginal/sparse/counts.rs) and make every net difference to the detached root explicit. On recovered sites use the informative ancestor's reference and counts instead. Merge explicit rows and split groups at missing and gap boundaries. Where a junction gap leaves the detached component independent, its changes cancel. Verify change completeness position by position on small fixtures.

Prepare gap endpoints and projected alignment event boundaries once for SPR. Reuse the fitted count index when aligned and rebuild it with the missing cuts otherwise. Reject unaligned queries. Only the small-fixture oracle expands sites individually.

### Accept, repair and verify

A rejected proposal drops its scratch. For a winner, recheck the stay and candidate with untruncated propagation on the affected paths and fresh products for uncertain rows. Compare against the same lengths, rates and history that will be installed. Require a finite positive improvement above a numerical margin calibrated against rebuilds. Profile folding alone gives no guarantee on the sign of a sum over many sites. Defer close calls to a rebuild or keep the stay.

Apply one edit across partitions. Record the old adjacency, keys, names, lengths, edge histories, masks and optimizer bookkeeping needed for reversal. Update unknowns from direct children until coverage stabilizes, respecting [independent insertions](../algo/ancestral.md#substitution-histories-at-insertions). Refresh references and count roots for new or changed states. Reparenting alone can preserve a subtree's raw Fitch sequence while changing the incoming edge and its dependencies.

First implement one accepted move followed by a full fixed-model rebuild as the correctness reference. For production, test sequential local repair against that reference. Seed both changed neighborhoods, recompute along the connecting path and send outward changes until coverage, origins and profiles stabilize. Keep absolute normalization changes separately or invalidate absolute totals until the sweep rebuild. A versioned dirty direction must be repaired before any score, filter or optimizer consumer reads it. Never reuse the old whole-tree count snapshot as a valid edited index. Keep validated local replacements for the sweep and rebuild the ordinary index at the boundary.

Aim for one complete evaluation per sweep, plus exceptional rebuilds. Keep an undo log for the sweep, compare realized and predicted gains before changing rates or fitting global lengths, and undo a worsening batch. Recheck failed batches one move at a time for diagnosis. A memory limit can end a sweep early. Avoid simultaneous speculative commits until dependencies can be checked across moves.

### Scaling and work order

**Sequence information.** Store the root sequence once. Each additional node usually needs only a few substitutions and indels on its incoming edge. Across the tree the resolved history takes space proportional to alignment length plus total substitutions, indel events and indel payload letters. The working hypothesis is that denser sampling of a population adds progressively less new sequence information per tip. A small constant number of edits per tip would still give linear growth with a small coefficient.

Test this on nested subsamples of the same population and alignment. At each doubling report total history bytes and incremental bytes per added tip. Measure unknown runs and ambiguity records separately since sample-specific missingness can grow even when the resolved sequences are identical. Track graph storage, likelihood profiles, count caches and walk scratch independently. The [cache measurements](../reports/2026-12-27-sparse-cache-scaling.md) measured allocation volume during updates and do not establish how much sequence information a larger sample adds.

**Search locality.** A ladder can require a long walk and a star can expose every sibling in one step.

For $P$ prunes let $V$ be all visited edges, $C$ all scored candidates and $A$ accepted moves. Target sweep cost is one full evaluation plus the sum over $V$ of edit and message work, over $C$ of row work times length trials, and over $A$ of repair work. No full-tree term per prune, candidate or routine acceptance. With bounded work per prune and bounded repair, this is linear in $P$ plus the evaluation. Bound visits as well as radius. Track scratch by peak live path edits, changed rows, interval fragments, buffered finalists and undo records across workers. Report how often limits truncate the search.

| Stage | Status and test for proceeding |
| --- | --- |
| [1. Fixed-length scoring](../issues/M-optimize-spr-placement-score.md) | Mostly complete. The scorer matches per-site expansion and rebuilt forest budgets on small fixtures. It accepts a supplied junction gap mask. |
| [2. Read-only binary walk](../issues/M-optimize-spr-pruned-walk.md) | Reference implemented for covered paths. Both product methods reproduce the stay and all ten alternative edge midpoints on the binary-cut fixture. |
| [3. Coverage, indels and polytomies](../issues/M-optimize-spr-pruned-walk.md) | Reference implemented. Fixed-length tests compare the stay, edge splits and vertex placements with rebuilds, including disconnected and reconnected components. |
| [4. Exhaustive locality measurements](../issues/M-optimize-spr-pruned-walk.md#stage-4-locality-measurements) | Driver, locality tests and [first results](../reports/2026-12-27-spr-locality.md) on four datasets. Per-prune work carries no full-tree term. Beyond distance two almost no row changes, so measure a propagation stop before any incremental row scheme. Replacement rarely ran on the sampled fits. Allocation bytes, partitions and synthetic shapes remain. |
| [5. Filtering and length fitting](../issues/M-optimize-spr-pruned-walk.md) | [Calibration implemented](../reports/2026-12-28-spr-search.md). Revisit thresholds on parsimony-built trees after the gap model decision. Filtered runtime remains unmeasured. |
| [6. One accepted move](../issues/M-optimize-spr-sweep.md) | Apply one edit, rebuild at fixed model and lengths, compare predicted and realized gain, then verify rollback. |
| [7. Sequential repair and integration](../issues/M-optimize-spr-sweep.md) | Compare successive repairs with rebuilds, including a second move through an edited region. Integrate with optimizer convergence and history. Enable the option after measuring scaling and realized gain. |

Include ambiguity, rare states, missing clades that regain evidence, repeated insertions, overlapping deletions, inverse moves, root-adjacent cuts, tiny lengths, wide polytomies and split alignments. Compare with folding disabled on small trees to separate numerical error from representation error. Reuse the [rerooting harness](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_reroot.rs) and [count replay checks](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_count_cache.rs).

Double tips, alignment length, variable sites, missing boundaries, indel letters, degree and radius separately. Include balanced trees, ladders and stars, rejection-heavy and acceptance-heavy sweeps. Report wall time and allocations per prune, peak RSS above a fitted baseline, stored versus touched rows by kind, path depth, propagation distance, sibling reads, count rebuilds and fallback frequency. Give medians, tails and maxima. Compare time and fixed-model gain with ordinary optimization on the reference datasets below, then revisit both 20,000-tip seeds. Choose radius, slack, stopping tolerance and repair policy from these measurements.

## Design option for SPR — symmetric directional messages

The [column homology experiment](../reports/2026-12-28-spr-search.md#column-homology-experiment) reopened this deferred option. With gaps treated as missing, every sampled winner preserved connectivity, making continuous propagation across unobserved subtrees relevant to the whole substitution fit. The [directional edge message proposal](sparse-directional-edge-messages.md) sets out the prototype and adoption criteria. The key change for SPR is to carry shared outside profiles across unobserved subtrees on the edges themselves. The latent reference and exact counts are inherited unchanged there. Prototype this alongside the existing walk and measure storage and propagation costs before choosing the production representation.

For an inherited site under a stationary reversible model, join the two sides across an edge of length $t$ as

$$
\sum_{i,j} \pi_i L_u(i) P_{ij}(t) L_v(j).
$$

Detailed balance makes this expression invariant under exchanging the endpoints. A prune or regraft could then use the same operation regardless of which side contains the root. Apply the prior once per connected component at each site. A side without evidence contributes a neutral factor. A gap separating independent insertions requires separate component priors.

Keep the full likelihood update after ordinary rerooting. Rerooting is infrequent, and the value of symmetry here is simplifying the SPR walk. Use the [rerooting tests](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_reroot.rs) to check both orientations against a full rebuild, including changes in coverage and insertion origins.

## Findings from the retired implementation

The December 15 trials compared optimized trees under the same substitution model. IQ-TREE measured sequence log-likelihood gains of 8.7 on ebola/362, 47.6 on rsv/a/1000, 102.1 on mpox/clade-ii/2000 and 410.5 on sc2/5100 over optimization without SPR. The last two runs reached ten rounds while moves were still being accepted. A parsimony filter with slack one retained nearly all the gain on mpox and sc2, but filtering lost 15 to 20 percent on RSV. The experimental local screen missed candidates.

For a future implementation, compare each predicted gain with the realized change after rebuilding under a fixed model. Include reinsertion at the original position, multiple partitions, polytomies and missing subtrees. The old walk had to restore the outside posterior where a newly attached subtree brought evidence to a previously unobserved site. A gap in a reference sequence alone cannot identify those sites.

The large-tree run at revision `2da9d25ce` on 20,000 samples with seed 1 hit the subtree group count guard during the final branch-length fit. Seed 2 completed. Removing the walk retires that reproducer. The underlying pairing question remains open. Preserve the guards and compare compressed pairs with a per-site expansion before reintroducing topology moves.

## Decisions (maintainer, 2026-12-26)

The original implementation was removed. Reimplement the method on a simplified sparse likelihood representation. The walk was built on the sparse code as it stood; carrying it through the planned simplification of that code costs more than rebuilding it afterwards. The earlier measurements above describe the retired implementation.

1. **Remove the probabilistic SPR machinery whole**: `partition/marginal/sparse/{walk.rs, walk/, attach.rs, regraft_round.rs}`, `optimize/topology/regraft.rs`, the `ProfilePath`/`ProfileFrame` half of `path_states.rs`, and the `--regraft-radius` and `--regraft-slack` surface with its generated schemas, contracts and docs. `PathStates`, `PathSeq`, `NodeSeq` and `count_states` stay: the backward and forward passes use them.
2. **The parsimony SPR of the native builder stays** ([packages/treetime/src/build/spr.rs](../../packages/treetime/src/build/spr.rs)). It searches the MAT under parsimony and shares nothing with the sparse likelihood walk.
3. **The experimental local screen goes with the walk** (`walk/local.rs`, `walk/local/product.rs`). It never reached the CLI and its accuracy is unresolved.
4. **The tracelog drops `phase` and keeps `objective`**: `log_lh`, `log_lh_seq`, `log_lh_indel`, `indel_rate`, `objective`. Without regrafting the phase is constant in every row of every run, while the objective still distinguishes runs with and without `--no-indels`. `OptimizePhase`, `LoopState::phase`, `LoopState::objective_indels()` and `fn regraft_phase()` go with it; `fn final_phase()` stays, since its extra evaluation after a topology change is not regraft-specific.
5. **`test_attach.rs` is deleted whole**, with nothing lifted out of it. Its place is taken by a strengthened rerooting-invariance test, which must be written and passing *before* the deletion commit. Rerooting cuts the tree at an arbitrary edge, so it exercises the same forward/backward consistency that the reattachment identities guarded. Building on `fn test_prop_marginal_sparse_log_lh_root_invariance()` ([ancestral/__tests__/test_marginal_root_invariance_prop.rs](../../packages/treetime/src/ancestral/__tests__/test_marginal_root_invariance_prop.rs)) and `fn test_sparse_reroot_keeps_log_lh()` ([sparse/__tests__/test_reroot.rs](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_reroot.rs)), it adds:
   - the per-edge identity, that `msg_to_parent` against `msg_to_child` reproduces the total at *every* edge and not only at the root cut. This is the pairing of [edge_profiles.rs](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs), so it also puts a standing check on the pairing underflow;
   - node posteriors, not only the total log-likelihood, compared between the carried reconstruction and one rebuilt on the rerooted tree;
   - a reroot at every internal node, rather than one chosen position;
   - gaps, `N`, ambiguity codes and polytomies, which the current property generator excludes, and a reroot followed by its inverse.
6. **Order of work.** Record what the walk established before deleting it; retire the user-facing surface and regenerate the contracts; delete the modules and their tests; then collapse what the walk alone forced, namely `combine_scaled` with `Scale` and `ScaledMessage` back into `combine_messages` (the log scale has no other caller, and neither has `log_softmax_with_log_norm_inplace`), `states_at`, and `state_subs` with `state_indels`. The likelihood cleanup follows against its own proposals, and the reimplementation last.

The former walk no longer exercises the pairing failure. Current [edge pairing](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs) relies on the common refinement from forward division. A three-way join needs its own multiplicity and per-site checks.
