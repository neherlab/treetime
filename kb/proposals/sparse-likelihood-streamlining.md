# Streamline the sparse likelihood passes

The [follow-up proposal](sparse-likelihood-layout-and-arithmetic.md) covers message layout, canonical counts and likelihood arithmetic after the port.

## Port after removing likelihood SPR

The original proposal below compares the pre-port branch with `sparse-dense-indel-handling`. The port uses `5a4bec45f` as the reference for [independent insertion origins](insertion-substitution-origins.md) and reconstruction. It retains the shared Fitch observations and `ObservationRanges` on this branch. The following findings supersede the dependency list and the proposed outside-carry experiment below.

- **One forward layout.** Division lists the explicit sites and reference changes once. The propagated message and child posterior reuse that division. [Edge pairing](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs) reads the resulting counts and visits inherited sites only. Checking the likelihood across a cut also requires the equilibrium factor for each origin on that edge.
- **One production counting path.** [FitchCounts](../../packages/treetime/src/partition/marginal/sparse/counts.rs) shares interval counts across branches. Following the [local indel experiment](../reports/2026-12-26-sparse-local-indel-counts.md), the passes use Fitch residues directly. Insertions add their stored letters and deletions subtract theirs. Neither event needs a synthetic label through a gap. Only the retired walk needed a second block-count index for replay. Origin integration reads variable sites directly, avoiding a temporary candidate list and `CandidateSites::from_sorted`.
- **No stored outside carry.** In the reference code the only production caller of `complete_message` was attachment scoring. The remaining caller was a test helper. Reconstruction inherits calls at unsupported sites, including sampled calls, without drawing another state. Consequently production has zero completion queries at any depth. [Posterior completion](../../packages/treetime/src/partition/marginal/sparse/missing.rs) is compiled only for tests and needs no `VarPosMap::merge`. This changes output semantics compared with the old carry, so timings alone cannot decide between them.
- **No edge copy of the child mask.** Both passes already have the resolved node ranges. Backward edges store the origins that distinguish an independent component from ordinary inheritance. A site unknown throughout a subtree cannot start a component there. The broader [gap and unknown proposal](gap-and-unknown-semantics.md) also covers the representation after topology edits, a separate question from likelihood accounting.

The [analytic tests](../../packages/treetime/src/partition/marginal/__tests__/test_insertion_origins.rs) cover tip, internal and repeated origins and the connected unknown control. The [rerooting test](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_reroot.rs) expands origin factors independently of the compressed count tree. The [group tests](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_group_profiles.rs) check cached counts after length and reference changes and compare edge pairs with site expansion.

### Reference runs

Two release builds ran `optimize` with the supplied `optimize.yaml` files, sparse representation and eight threads. The first already used independent insertions. The second removed the edge copy of the child mask and the temporary list for counting explicit sites in origins. The model JSON, node data, Newick and NEXUS files matched byte for byte between builds on Ebola/362, mpox/clade-ii/2000 and Lassa/L/500. Concurrent builds and tests preclude a speed comparison. Neither run used the old outside carry.

The remaining [cost of validating the count cache](../issues/N-sparse-count-cache-validation-cost.md) is worth measuring before adding a new invalidation mechanism.

## Problem before the port

The sparse marginal passes carry bookkeeping that exists only because the forward and backward messages are built as two independent layouts and reconciled afterwards by counting. Pairing them across an edge needs a running tally, a recount of explicitly listed sites, a relabelling map built from the edge's Fitch substitutions, and three subtractions each guarded against underflow. The same split shows in the three near-parallel candidate-site builders and in the stored outside carry.

[Insertion origins](insertion-substitution-origins.md) re-derive those layouts anyway: a partial group has to split wherever an insertion starts. This proposal separates the changes that the insertion model forces from the ones that stand on their own, so that the second group is not held hostage to the first.

The evidence is a reading of this branch against the implementation on `sparse-dense-indel-handling`, where the insertion model was built: [start an independent substitution history at each insertion](https://github.com/neherlab/treetime/commit/bcf628910cce9cd5c374a09c424f3ddc03a4a0bb), [carry insertion components through the sparse backend](https://github.com/neherlab/treetime/commit/16c7633fd6c2b6a530f806ad2d2d819507c0fe73) and [inherit parent calls at sites without descendant evidence](https://github.com/neherlab/treetime/commit/cd4d00a83fbc88f85b249489cf8ac64a579b2a68). Nothing here is measured. The line counts below are structural evidence, not a performance claim, and that branch's code has not been built or run in this context.

## 1. Make the forward layout a refinement of the backward layout

`fn visit_edge_profiles()` ([edge_profiles.rs](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs)) reconstructs the pairing arithmetically: `fn visit_fixed_pairs()` carries a `taken` tally per subtree group, `fn listed_by()` recounts the sites the other side lists explicitly, a `changes` map relabels child states from `fitch_subs()`, and three `checked_sub()` calls guard the subtraction. Every one of those guards is an error path that cannot be reached by a correct input.

Adopt the invariant instead: **the forward division refines the child layout.** Every reference change and explicit site on either side is listed in the forward message with its child label, so within each remaining group the subtree has exactly one fixed table, the default included. Pairing then walks the outside groups and reads the subtree table at each group's first position. The outside counts become authoritative, the tally and the recount disappear, and `fn visit_edge_profiles()` no longer needs the edge observation at all. On the reference branch this is 64 lines against 153 here.

This is the real fix for the profile pairing underflow. Deleting the regraft walk made that fault unreachable; this makes it unrepresentable. The change does not depend on insertion semantics and can land first.

## 2. Settle gap and unknown before the passes

`fn own_state()` ([backward.rs](../../packages/treetime/src/partition/marginal/sparse/backward.rs)) maps every position in `non_char` to the gap character, so an absent observation and an uninformative one are indistinguishable downstream. The insertion model cannot tolerate that: an insertion origin receives the equilibrium prior and contributes one `log Z`, while an unknown receives the parent's propagated posterior and contributes nothing. The reference branch encodes the distinction as an `origins` range list on the backward edge, computed as the child's covered sites minus the sites with no data below.

[Gap and unknown semantics](gap-and-unknown-semantics.md) therefore stops being a cleanup and becomes a prerequisite. Its own worked example states the requirement: replacing the gaps with unknown observations in the two-insertion case must restore the ordinary connected likelihood.

## 3. Insertion origins

With 1 and 2 in place, the model of [insertion origins](insertion-substitution-origins.md) applies to the sparse backend: split shared profiles at insertion boundaries, exclude a new component from the parent's product, initialise it with the equilibrium prior on the downward pass, and add its `log Z` once. Branch objectives, transition counts and dwell times continue to use the sites covered at both endpoints, so an insertion contributes no substitution time on its own edge.

## 4. Replace the stored outside carry with an on-demand completion

`SparseNodeState` carries `outside` ([storage/sparse.rs](../../packages/treetime/src/partition/storage/sparse.rs)), maintained by `Outside::equilibrium()`, `fn outside_at_missing()` and `fn propagate_outside()` ([forward.rs](../../packages/treetime/src/partition/marginal/sparse/forward.rs)), and read through `fn posteriors()`, `fn own_posterior_at()` and `Outside::at()`. The reference branch deletes the field and the three functions, leaving `SparseNodeState` as a profile and its MAP changes, and computes the parent-side message on demand: walk to the first informative ancestor, accumulate the branch length, propagate once, and mark the result for lookup only so that it adds neither likelihood nor site counts.

That trades a constant-time lookup for a walk proportional to the depth of the missing run, and it is a win only if these lookups serve reconstruction output rather than the inner loop.

> [!IMPORTANT]
> **Investigation required.** Measure how often the completion is queried, and at what depth, on the three sparse reference trees before removing the carry. Report wall time and peak resident memory for both forms.

Adopting this repeals a proposal that currently records the opposite: [one outside carry](sparse-missing-data-one-outside-carry.md) marks the stored `Outside` as **Done**. Whichever way the measurement falls, that note needs rewriting.

## 5. Collapse the candidate-site builders

`fn combine_child_messages()` ([backward.rs](../../packages/treetime/src/partition/marginal/sparse/backward.rs)), `fn compute_msg_to_child()` and the edge body of the forward pass ([forward.rs](../../packages/treetime/src/partition/marginal/sparse/forward.rs)) each compute an event capacity by hand and apply their own rules for the state slot and the reference slots before relabelling and filling missing references. The three rule sets differ in ways that are not obvious from reading them side by side. Under the invariant of change 1 the two forward builders describe the same layout and should collapse into one.

The `preserve` parameter of `fn group_specs()` ([message.rs](../../packages/treetime/src/partition/marginal/sparse/message.rs)) exists only so that the forward pass can keep a group alive for the second message; the reference branch drops it from the signature.

## What a reimplementation needs back

Removing the regraft walk took six items that had no other caller. Three of them are load-bearing in the reference branch's own, walk-independent code, and will have to be re-derived:

| Removed | Needed by |
| --- | --- |
| `ProfilePath`, `ProfileFrame` | the reference-count cache of its `sparse/counts.rs` |
| `VarPosMap::merge()` | the on-demand completion of its `sparse/missing.rs` |
| `CandidateSites::from_sorted()` | its sparse backward pass |

`fn profile_node_sequences()` and `fn optimal_branch_length()` serve tests there. `fn combine_scaled()` with `Scale` and `ScaledMessage`, `fn log_softmax_with_log_norm_inplace()`, `fn state_subs()` and `fn state_indels()` appear only in their defining modules on that branch, so those collapses hold.

## Order and validation

1. Gap and unknown semantics, as the prerequisite.
2. The layout refinement invariant and the pairing collapse, which stand alone and close the underflow.
3. Insertion origins.
4. The outside carry, after the measurement above.
5. The candidate-site builders, once 2 fixes the layout they describe.

Each step compares sparse against dense likelihoods, posteriors, transition counts and edge coverage on small trees, exercising unknowns, partial ranges, missing columns and a one-site insertion, and then runs optimization from the Ebola, mpox and Lassa reference trees. Steps 1, 2 and 5 change no result and must leave the outputs byte-identical; step 3 changes the likelihood and needs the analytic cases of its own proposal.

Every actionable item above still has to be extracted into its own issue, per the [knowledge base rules](../README.md), before this proposal stops being read.
