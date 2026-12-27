# Separate sparse likelihood layout, counts and arithmetic

**Follow-up to [sparse likelihood streamlining](sparse-likelihood-streamlining.md).** At `3cf348f44` the two passes already use Fitch residues directly, share a persistent interval index and use a common list of explicit sites for forward division and multiplication. The [local indel work](../reports/2026-12-26-sparse-local-indel-counts.md) removed synthetic references through gaps. This proposal concerns what happens once the Fitch history is available.

**Status.** Sections 1–5 are implemented. The layout and arithmetic are in [layout.rs](../../packages/treetime/src/partition/marginal/sparse/layout.rs) and [message.rs](../../packages/treetime/src/partition/marginal/sparse/message.rs). See the [algorithm notes](../algo/ancestral.md#message-combination-and-partial-groups) for the current behavior.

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

Use canonical counts in alphabet order from [FitchCounts](../../packages/treetime/src/partition/marginal/sparse/counts.rs). The full composition is retained through Fitch model inference and dropped at marginal conversion. For each canonical residue $c$,

$$
D_c = C_c - E_c - \sum_g P_{g,c}.
$$

$C_c$ counts covered Fitch residues at this node, $E_c$ counts explicit candidates with that residue and $P_{g,c}$ excludes those candidates. Compute $D_c$ with checked integer subtraction. A candidate without a canonical reference contributes its own likelihood once and consumes no canonical count. Forward division uses the child's counts even when a substitution changes the lookup in the parent.

Keep two concepts distinct. **Likelihood multiplicities** weight each row's own log normalizer. **Stored counts** describe where the normalized profiles ended up after folding. For example, suppose ten covered A sites include four in a partial range, with one of those four explicit. Evaluate six default sites, three partial sites and one explicit site. If the explicit profile folds into the retained partial row, store counts six and four. The likelihood still uses the original six, three and one. A zero-count row contributes nothing even when its log normalizer is non-finite.

The default product can be prepared first for use by partial rows. Accumulate its weighted normalizer last so the group stream need only be consumed once. Preserve the order of floating-point sums where possible.

## 3. Carry the forward correspondence through multiplication

[Forward division](../../packages/treetime/src/partition/marginal/sparse/forward.rs) already refines the child layout. Propagation preserves its ranges and counts. Before this change multiplication copied ranges, looked up the child group again at a representative position and constructed new factor lists.

Retain the corresponding subtree table and origin status for each division group until multiplication finishes. Borrow the existing ranges and counts. Keep the default case implicit and preserve boundaries required for [edge pairing](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs). Compare a short-lived mapping with retaining the current lookup. A mapping saves reconstruction work but adds storage and must remain valid through propagation. Posterior folding may change the output layout after multiplication.

## 4. Treat insertion origins as component roots

At an ordinary root and at an [independent insertion](../decisions/ancestral-insertion-origins.md), a subtree likelihood vector $L$ contributes $\log(\pi^T L)$ in addition to its accumulated scale. The root also needs a posterior. An insertion contributes the scalar once upwards and receives $\pi$ downwards. Its incoming edge has no substitution time for that site.

Investigate replacing the dummy message in [origin_log_lh](../../packages/treetime/src/partition/marginal/sparse/backward.rs) with a traversal of the subtree rows restricted to origin ranges. A shared integration routine is useful only if it preserves root normalization and avoids a second traversal of ordinary root sites. Consider skipping upward propagation of origin-only rows separately. A shared row can serve both inherited and inserted positions, and explicit origin keys are needed on the way down.

## 5. Build explicit positions from sorted inputs

Backward candidates are the union of child substitutions and child explicit positions, restricted to sites covered at the combining node. Forward candidates use the edge substitutions and explicit positions at either end, restricted to the child. Ignore parent evidence at origins. Indels change coverage and component boundaries without creating one candidate per letter.

Compare the [current event sort](../../packages/treetime/src/partition/marginal/sparse/candidate_sites.rs) with a merge of sorted inputs. Forward has few streams. Backward can have many children, so a single strategy may be inappropriate. Preserve substitution precedence, input-specific references, missing factors and stable position order.

## Scope and acceptance

Keep the persistent count index, [cache ownership](../reports/2026-12-27-sparse-cache-scaling.md), insertion model, reconstruction and sampling rules, branch objective and native parsimony unchanged. No scientific change is intended.

For each step compare likelihoods, posteriors, edge pairs, transition counts, dwell times and reconstructed calls with the current implementation. Use per-site expansion and dense comparisons on small trees, including overlapping missing runs, unknowns, gaps, ambiguities, repeated origins, rerooting and polytomies. Check folding separately with the worked example above. Repeat the [three release comparisons](../reports/2026-12-26-sparse-local-indel-counts.md#reference-runs) and investigate any output difference. Measure time and peak memory in isolated runs before claiming a performance gain.

### Verification of sections 1 and 2

The [group tests](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_group_profiles.rs) check both folding outcomes for the ten-site example, overcounts, and removal of a missing factor from finite and impossible default products. All 427 focused tests passed. The workspace run passed 8,359 tests with 25 skipped. Sparse release optimization on Ebola/362, mpox/clade-ii/2000 and Lassa/L/500 matched the pre-refactor model JSON, node data, Newick and NEXUS files byte for byte. Concurrent testing precludes a timing comparison.


### Outcome of sections 3–5

Division now replaces the parent factor with the divided group index and retains the subtree factor. It hands the counts and shared range storage to multiplication. This costs one temporary list per edge with partial groups and avoids reconstructing the correspondence. The list expires before processing the next edge on that path.

Insertion integration walks the subtree range index, including default spans, and accumulates counts by table in first-appearance order. It skips propagation for explicit origin sites and partial groups wholly within origins. A mixed group still propagates. The ordinary root needs a normalized posterior from the log-space product, while each insertion needs only the scalar from a normalized subtree row. They retain separate evaluation paths to avoid another root traversal.

Candidate construction uses a direct merge for the forward edge and backward nodes with at most two children. Wider nodes sort a single list of substitutions and explicit rows stably. A substitution carries both references in one event. The first explicit row supplies the fallback, and the last substitution for a position wins. The [candidate tests](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_candidate_sites.rs) compare the result with an independent ordered map.

### Verification of sections 3–5

The focused suite passed all 418 tests, including the map comparison and the [mixed origin regression](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_group_profiles.rs). The map comparison supersedes the old tests of independent slot insertion order. All twelve release outputs matched `999d1cfc0` byte for byte on the three reference datasets.

A temporary optimized Rust harness compared the old event sort with the new candidate builders on identical sorted position streams. It used a one-byte stand-in for the residue, checked positions and references for equality, and counted allocator requests. The table gives median nanoseconds per construction over five batches and allocation calls per construction. Each input supplied 64 explicit positions and 16 substitutions, except the second forward input which supplied only explicit positions. The stride was 11 with successive inputs offset by 31 modulo 704. Timings include candidate ordering and exclude preparing the already sorted inputs, mask checks and subsequent likelihood arithmetic.

| Case | Old ns | New ns | Old allocations | New allocations |
| --- | ---: | ---: | ---: | ---: |
| Forward | 2,939 | 1,928 | 3 | 2 |
| Two children | 3,296 | 2,736 | 4 | 2 |
| 64 children | 175,118 | 130,031 | 5 | 4 |

A heap merge took about 379 µs for the 64-child case in an earlier trial, motivating the stable sort for wide nodes. With four fully overlapping positions per input the direct merge was slower, from 112 to 142 ns forward and 119 to 200 ns for two children. These results depend on the size and overlap of the streams.

Single release runs without concurrent compilation or tests used sparse optimization, eight threads and each dataset's supplied configuration. The small candidate benchmark gains did not translate into a measured end-to-end speedup. Repeated runs would be needed to estimate the differences reliably.

| Dataset | Before seconds | After seconds | Before peak KiB | After peak KiB |
| --- | ---: | ---: | ---: | ---: |
| Ebola/362 | 0.44 | 0.45 | 68,828 | 70,196 |
| mpox/clade-ii/2000 | 22.40 | 23.65 | 833,364 | 835,160 |
| Lassa/L/500 | 8.32 | 8.39 | 478,808 | 479,248 |
