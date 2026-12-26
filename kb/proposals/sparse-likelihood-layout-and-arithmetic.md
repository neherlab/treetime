# Separate sparse likelihood layout, counts and arithmetic

**Follow-up to [sparse likelihood streamlining](sparse-likelihood-streamlining.md).** At `3cf348f44` the two passes already use Fitch residues directly, share a persistent interval index and use a common list of explicit sites for forward division and multiplication. The [local indel work](../reports/2026-12-26-sparse-local-indel-counts.md) removed synthetic references through gaps. This proposal concerns what happens once the Fitch history is available.

**Status.** Sections 1 and 2 are implemented in [layout.rs](../../packages/treetime/src/partition/marginal/sparse/layout.rs) and [message.rs](../../packages/treetime/src/partition/marginal/sparse/message.rs). See the [algorithm notes](../algo/ancestral.md#message-combination-and-partial-groups) for the current behavior. Sections 3–5 remain open. Reusing division counts still leaves the group correspondence in section 3 to reconstruct.

## 1. Describe the rows before evaluating them

Before this change [combine_messages](../../packages/treetime/src/partition/marginal/sparse/message.rs) selected factors, multiplied profiles, accumulated likelihood, decided which rows to retain and maintained their counts. A reader has to follow the folding decisions to see how the alignment was partitioned.

For each combination, describe three disjoint sets of covered sites. Here “explicit” means a candidate for individual calculation, including one that will fold away.

| Input to the calculation | Factors | Multiplicity |
| --- | --- | --- |
| Default row per canonical Fitch residue | Default profiles of all inputs | Covered remainder for that residue |
| Partial row per group and residue | Default profiles with the group's specified replacements and missing factors | Count over its ranges excluding explicit positions |
| Explicit position | Site-specific profiles or the corresponding shared profiles in each input | One |

A missing child supplies the identity. Exclude positions masked at the node itself. Each partial group must have the same factors throughout its ranges. Keep the existing bound on grouping at high-degree nodes. An iterator can deliver a group, its factors and its counts together. Materializing every group up front would make inspection easier but could undo that bound.

The numerical routines evaluate the supplied rows, returning a normalized profile and its log normalizer. An output step then decides which profiles to store. Preserve the existing log-space products, fallback for non-finite terms, and [folding criterion](../decisions/sparse-fold-relative-tolerance.md).

## 2. Count once, before folding

Use canonical counts in alphabet order from [FitchCounts](../../packages/treetime/src/partition/marginal/sparse/counts.rs). The full Fitch composition remains available to consumers that need gap or ambiguity slots. For each canonical residue $c$,

$$
D_c = C_c - E_c - \sum_g P_{g,c}.
$$

$C_c$ counts covered Fitch residues at this node, $E_c$ counts explicit candidates with that residue and $P_{g,c}$ excludes those candidates. Compute $D_c$ with checked integer subtraction. A candidate without a canonical reference contributes its own likelihood once and consumes no canonical count. Forward division uses the child's counts even when a substitution changes the lookup in the parent.

Keep two concepts distinct. **Likelihood multiplicities** weight each row's own log normalizer. **Stored counts** describe where the normalized profiles ended up after folding. For example, suppose ten covered A sites include four in a partial range, with one of those four explicit. Evaluate six default sites, three partial sites and one explicit site. If the explicit profile folds into the retained partial row, store counts six and four. The likelihood still uses the original six, three and one. A zero-count row contributes nothing even when its log normalizer is non-finite.

The default product can be prepared first for use by partial rows. Accumulate its weighted normalizer last so the group stream need only be consumed once. Preserve the order of floating-point sums where possible.

## 3. Carry the forward correspondence through multiplication

[Forward division](../../packages/treetime/src/partition/marginal/sparse/forward.rs) already refines the child layout. Propagation preserves its ranges and counts. Multiplication currently copies ranges, looks up the child's group again at a representative position and constructs new factor lists.

Retain the corresponding subtree table and origin status for each division group until multiplication finishes. Borrow the existing ranges and counts. Keep the default case implicit and preserve boundaries required for [edge pairing](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs). Compare a short-lived mapping with retaining the current lookup. A mapping saves reconstruction work but adds storage and must remain valid through propagation. Posterior folding may change the output layout after multiplication.

[Track forward layout reuse](../issues/N-sparse-forward-group-reconstruction.md).

## 4. Treat insertion origins as component roots

At an ordinary root and at an [independent insertion](../decisions/ancestral-insertion-origins.md), a subtree likelihood vector $L$ contributes $\log(\pi^T L)$ in addition to its accumulated scale. The root also needs a posterior. An insertion contributes the scalar once upwards and receives $\pi$ downwards. Its incoming edge has no substitution time for that site.

Investigate replacing the dummy message in [origin_log_lh](../../packages/treetime/src/partition/marginal/sparse/backward.rs) with a traversal of the subtree rows restricted to origin ranges. A shared integration routine is useful only if it preserves root normalization and avoids a second traversal of ordinary root sites. Consider skipping upward propagation of origin-only rows separately. A shared row can serve both inherited and inserted positions, and explicit origin keys are needed on the way down.

[Track component integration](../issues/N-sparse-origin-integration.md).

## 5. Build explicit positions from sorted inputs

Backward candidates are the union of child substitutions and child explicit positions, restricted to sites covered at the combining node. Forward candidates use the edge substitutions and explicit positions at either end, restricted to the child. Ignore parent evidence at origins. Indels change coverage and component boundaries without creating one candidate per letter.

Compare the [current event sort](../../packages/treetime/src/partition/marginal/sparse/candidate_sites.rs) with a merge of sorted inputs. Forward has few streams. Backward can have many children, so a single strategy may be inappropriate. Preserve substitution precedence, input-specific references, missing factors and stable position order.

[Track candidate construction](../issues/N-sparse-candidate-site-merge.md).

## Scope and acceptance

Keep the persistent count index, [cache ownership](../issues/N-sparse-count-cache-validation-cost.md), insertion model, reconstruction and sampling rules, branch objective and native parsimony unchanged. No scientific change is intended.

For each step compare likelihoods, posteriors, edge pairs, transition counts, dwell times and reconstructed calls with the current implementation. Use per-site expansion and dense comparisons on small trees, including overlapping missing runs, unknowns, gaps, ambiguities, repeated origins, rerooting and polytomies. Check folding separately with the worked example above. Repeat the [three release comparisons](../reports/2026-12-26-sparse-local-indel-counts.md#reference-runs) and investigate any output difference. Measure time and peak memory in isolated runs before claiming a performance gain.

### Verification of sections 1 and 2

The [group tests](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_group_profiles.rs) check both folding outcomes for the ten-site example, overcounts, and removal of a missing factor from finite and impossible default products. All 427 focused tests passed. The workspace run passed 8,359 tests with 25 skipped. Sparse release optimization on Ebola/362, mpox/clade-ii/2000 and Lassa/L/500 matched the pre-refactor model JSON, node data, Newick and NEXUS files byte for byte. Concurrent testing precludes a timing comparison.
