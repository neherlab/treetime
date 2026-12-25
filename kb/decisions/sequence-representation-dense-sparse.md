# Dense and sparse sequence representation

**TreeTime exploits low local diversity.** A site can vary across the tree and still require individual treatment in only a few messages. Fitch parsimony encodes the observations and supplies a reference at each node. Probabilistic inference describes sequence evolution in those coordinates. It evaluates every informative site, often by evaluating a shared probability vector once and counting how many sites use it.

This distinction matters even when every column in the alignment is polymorphic. Adding distant clades can increase the number of variable columns without increasing the diversity in a particular neighbourhood.

## Three distinct roles

| Role | Representation | What it answers |
|---|---|---|
| Parsimony | One root sequence per sparse partition, Fitch substitutions and indels on edges, node compositions and observations including leaf ambiguity, gap and unknown ranges | Which reference letter indexes a profile here, and what did we observe? |
| Probability | Subtree and outside messages, posterior profiles, shared vectors with counts and explicit exceptions | How much support does each possible state have under the substitution model? |
| Reconstruction | A resolved root and sparse edge edits, with leaf observations restored according to the output options | Which sequence and changes should we report? |

The [sparse partition](../../packages/treetime/src/partition/storage/sparse.rs) keeps the first two roles separate. The marginal passes can read the reference along a [path](../../packages/treetime/src/partition/marginal/sparse/path_states.rs) without materialising a sequence at every node. A new pass starts from the observations. An inferred change at one node must never silently relabel a shared vector or change the observations used in the next pass.

A reference letter is a lookup key. The most probable letter can differ from it, even for a shared profile. [Reconstruction](../../packages/treetime/src/partition/marginal/sparse/reconstruct.rs) records such corrections. [Resolved history](../../packages/treetime/src/partition/history.rs) can then reconstruct a requested sequence by replaying edits from the root. The parsimony chain decision ([ancestral-marginal-sparse-parsimony-chain.md](ancestral-marginal-sparse-parsimony-chain.md)) describes what went wrong when a parent's inferred letter became a descendant's reference.

## Local variation on a small tree

Consider two sites in four tips. The letters beside each tip give sites 1 and 2 in order.

```text
          ┌─ a   AA
      ┌─ X┤
      │   └─ b   AA
root ─┤
      │   ┌─ c   GA
      └─ Y┤
          └─ d   GA
```

Assume the sites use the same model and rate. In the upward message at X, both sites see the same two A observations on the same branches. They share one A profile with count two. At Y, site 1 uses the shared G profile and site 2 the shared A profile. At the root, site 1 combines conflicting evidence and needs separate evaluation. Site 2 uses the ordinary A profile.

Evidence from Y can make site 1 explicit again in the outside message to X. A site's status belongs to a particular message and direction. There is no global list of variable sites and no fixed radius around a substitution. As evidence becomes indistinguishable from the local shared profile, the site can rejoin that group.

## Which sites need their own profiles?

Within a partition, a message has a default profile per reference letter. A profile is a vector over **all** possible states. Even a site represented by a shared A profile can assign appreciable probability to G. Conversely, two sites can both favour A strongly and still require different vectors.

The marginal passes ([kb/algo/ancestral.md](../algo/ancestral.md#sparse-marginal-design)) inspect candidate sites such as incident substitutions, ambiguous observations, explicit sites arriving from neighbouring messages and positions where a Fitch gap has informative descendants. They also combine groups of sites that share the same pattern of available evidence.

The [combiner](../../packages/treetime/src/partition/marginal/sparse/message.rs) compares a candidate's normalised vector with the applicable shared vector. The relative folding rule ([sparse-fold-relative-tolerance.md](sparse-fold-relative-tolerance.md)) specifies the numerical approximation. A matching mode alone is insufficient. A folded site still contributes its normalisation to the likelihood. The same site can be explicit in one message and implicit in another.

## Missing data changes which profiles can be shared

A child with no residue evidence contributes a factor of one to the substitution likelihood. At a leaf, gaps and unknowns both have this effect. At an internal node, a position has no evidence below it only when **all** children lack evidence there. A Fitch gap at that node can coexist with informative descendants.

Suppose a parent has three children and several sites with reference A. Even when every observed letter is A, these sites can have different profiles.

| Children with evidence | Product of propagated child factors |
|---|---|
| 1, 2, 3 | $f_1 f_2 f_3$ |
| 1, 3 | $f_1 f_3$ |
| 2, 3 | $f_2 f_3$ |
| None | Flat subtree likelihood |

Here each $f_i$ is a vector and multiplication is componentwise. Which child is absent matters because its branch length and subtree evidence matter. Two observed children alone do not identify a profile.

The sparse algorithm sweeps range boundaries and groups spans with the same combination of child factors, including partial groups inherited from below. Disjoint spans can share a group. Within each group it counts sites by reference letter, excluding explicit exceptions. The [forward pass](../../packages/treetime/src/partition/marginal/sparse/forward.rs) refines parent and child groups together. An [edge objective](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs) counts each informative site once and skips sites without child evidence. A long missing run by itself should require only range bookkeeping.

The regraft walk ([kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md)) follows the same substitution model. Gaps and unknowns are equivalent as absent evidence. It updates Fitch indels and their sequence content after a move is accepted. Optional indel scoring for branch lengths or polytomies is a separate choice.

## What to report when evidence is absent

Where the entire child subtree lacks residue evidence, its posterior can still change as the parent's distribution propagates along a long branch. Its marginal mode may eventually reflect the equilibrium frequencies. Deterministic sparse reconstruction inherits the resolved parent residue wherever present. It reports no inferred substitution into or within an unobserved subtree. Structural gaps remain separate. Without imputation, output restores observed unknown and ambiguous leaf calls.

An explicit posterior query retains the propagated uncertainty. Posterior sampling has its own semantics. At a globally unobserved site the root has no parent to inherit from and the marginal prior is the equilibrium distribution. See missing data in [kb/algo/ancestral.md](../algo/ancestral.md#sparse-missing-data) and tip imputation in [ancestral-marginal-tip-reconstruction-and-imputation.md](ancestral-marginal-tip-reconstruction-and-imputation.md).

## Cost and intended regime

The [dense backend](../../packages/treetime/src/partition/storage/dense.rs) stores a vector of $K$ states at each of $L$ sites per distribution. The [v0 implementation](../../packages/legacy/treetime/treetime/sequence_data.py) groups identical constant columns but keeps a separate pattern for each column that remains variable after ambiguity resolution. Sparse v1 shares profiles locally, so columns with different global patterns can share work in one subtree.

For a sparse message with $E$ explicit sites and $G$ groups including the default, the profile values take up to $O(KE + K^2G)$ space. Each group has at most $K$ reference letters with a vector of length $K$ each. Add the range indices, counts, reference history and observations. Sum over the actual messages to estimate tree storage. Many distinct coverage patterns can be expensive even with very few substitutions.

In the target regime, neighbouring sequences differ at few sites and the Hamming distance between the parsimony reference and the inferred sequence is small on comparable, observed positions. This makes sparse edits economical. It is a performance assumption, never a cutoff on inference. Long branches, extensive ambiguity or fragmented coverage can reduce the advantage. Measure explicit profiles, groups, ranges and inferred corrections separately. The resolved history measurements ([kb/reports/sparse-resolved-history.md](../reports/sparse-resolved-history.md)) illustrate these diagnostics.

The sparse marginal representation has different memory costs from initial Fitch construction and optional node data ([kb/issues/M-ancestral-fitch-and-optional-node-data-store-full-sequences.md](../issues/M-ancestral-fitch-and-optional-node-data-store-full-sequences.md)). Where both backends are available, [automatic selection](../../packages/treetime/src/partition/algo/infer_dense.rs) currently chooses sparse. Use `--representation dense` for an independent comparison.

## Correctness checks

- **Change the reference while preserving the data.** Change an internal label and adjust incident edits and counts consistently. Compare substitution likelihoods, transition counts and resolved calls away from ties. The [reference test](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_group_profiles.rs) exercises this on a small tree.
- **Compare against dense inference.** Check per-edge objective changes, likelihoods and posterior vectors on [overlapping missing and gap runs](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_missing_data.rs). Account for folding tolerance and distinguish posterior differences from output conventions.
- **Check reconstruction separately.** Verify that a local MAP correction stays local, an unobserved clade inherits the parent call and extending a missing interval does not create one explicit entry per site. See the [MAP deviation](../../packages/treetime/src/ancestral/__tests__/test_marginal_map_deviation.rs) and [resolved history](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_resolved_history.rs) tests.
