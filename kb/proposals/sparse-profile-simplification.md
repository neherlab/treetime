# Merge sparse likelihood profiles and coalesce ranges after multiplication and propagation

> [!NOTE]
> Product dictionaries, indexed intersections and bit-identical raw propagation are implemented. The [measurements](../reports/2026-12-31-sparse-streamlining-profile-and-group-folding.md) compare disabled, exact and approximate group sharing. Scale transfers after propagation and the wider error checks remain open.

Proposal, 2026-12-30. Baseline `58e0e6f6d` plus the in-progress [composition index](sparse-composition-index.md). This describes a proposed change to message storage and evaluation. The current [folding decision](../decisions/sparse-fold-relative-tolerance.md) remains in force.

**Keep a genomic boundary only while the likelihood rows on its two sides need to differ.** After multiplication, strong evidence can make two distinct products equal. After propagation, differences between conditional likelihoods can shrink enough for the same fold. In both cases account for each original row's scale before discarding the distinction. Preserve observation masks and the positions needed for state changes independently.

The immediate experiment is to measure the additional merges available at each operation, including the cost of finding them. The long-term target is a message with a dictionary of profiles, an ordered map of exceptional intervals, explicit rows and one log-likelihood total. Factor combinations and their compositions can be transient.

## What would disappear

Suppose an outside message has the following layout. Each letter denotes a table of conditional likelihood rows keyed by the reference state. D is the default. A genuine explicit exception at position 117 overrides the interval map.

| Interval | Input | After product | After propagation |
|---|---|---|---|
| [100,120) | A | P | R |
| [120,150) | B | P | R |
| [150,170) | C | Q | R |
| [170,190) | D | D′ | D″ |
| [190,220) | A | P | R |

The product stores [100,150) and [190,220) pointing to P, and [150,170) pointing to Q. If P and Q propagate to equivalent rows, the next message stores [100,170) and [190,220) pointing to R. If R also matches the propagated default, it stores no exceptional interval here. Position 117 remains explicit until independently eligible to fold. A child missing on [110,140) still has that mask, regardless of which profile covers it.

Dictionary sharing saves row storage and repeated propagation. Coalescing adjacent intervals also removes endpoints from subsequent sweeps. Dropping a default-equivalent interval can remove two endpoints. Measure these effects separately. A thousand disjoint ranges may share one table and still cost a thousand intersections.

## Likelihood accounting

### One invariant for each operation

For a message M on its represented sites, write its unnormalized contribution to a state assignment x as

$$
\exp(B_M)\prod_{i} r_i(x_i).
$$

Here $B_M$ is the scalar `log_lh`. A row $r_i$ is selected from an explicit exception or by interval and reference state. The scalar contains all scales already extracted from the rows. A factor missing at a position contributes the identity vector of ones. A normalized uniform vector needs a compensating scale to represent that identity. A posterior already multiplied by the prior cannot substitute for an outside conditional likelihood.

The identity is for the complete represented contribution. A scalar cannot be apportioned arbitrarily over a subset of sites. Operations constructing a restricted message must either leave the scalar with the original owner and return rows only, or explicitly carry the scales required by their contract. Do not copy a full scalar into each piece of a split.

### Products already pay for their normalization

For each reference state s on an input intersection g, let $u_{gs}$ be the row product including any prior required at this vertex. Let $z_{gs}=\sum_j u_{gs,j}$ and $p_{gs}=u_{gs}/z_{gs}$. Use the existing log-space normalization in the implementation. For active counts $n_{gs}$, the complete output total is

$$
B_{\rm out}=\sum_k \sigma_k B_k+
\sum_{g,s} n_{gs}\log z_{gs}+\sum_{i\in E}\log z_i ,
$$

where $\sigma_k$ is +1 for multiplication and −1 for division, E contains the explicitly evaluated sites, and g includes the residual default region. Count only sites participating in this operation. Preserve separately computed inherited and clipped contributions exactly once.

[combine_messages](../../packages/treetime/src/partition/marginal/sparse/message.rs) already charges each original group, explicit site and remaining default multiplicity. It discards the individual normalizers after accumulation. Merge the normalized profiles **after** this charge. Never recompute the total from the merged counts and a representative normalizer. If an explicit result folds into a shared row, its original normalizer is still charged once. Its new shared membership affects future operations only.

For example, two disjoint pieces with 12 and 8 sites yield the same normalized row with normalizers 0.2 and 0.5. Store one row for 20 sites and retain $12\log(0.2)+8\log(0.5)$ in the total. Replacing that by $20\log(0.2)$ loses about 7.33 log units.

### Raw propagation needs a different rule

[propagate_raw](../../packages/treetime/src/partition/marginal/sparse/message.rs) currently applies the transition operator to each row and copies the scalar unchanged. With unequal equilibrium frequencies the ordinary sum of a propagated likelihood row can change. A raw row therefore has no separately stored normalization that can simply be dropped.

Start by merging bit-identical raw rows, which requires no adjustment. For proportional rows or tolerance-based comparisons, prefer **adjusting only the rows replaced**. For a raw candidate v and the final raw representative w, let $a(v)=\sum_j v_j$. Compare $v/a(v)$ with $w/a(w)$ under the chosen rule. On replacement add

$$
\Delta B = n\,[\log a(v)-\log a(w)] .
$$

Here n counts occurrences of this candidate row in the source message's actual domain. An explicit replacement uses one. A table replacement sums this expression over its reference letters. The representative remains raw. Unchanged rows add nothing. For v = (0.6,0.3,0.3,0.3) and w = (0.4,0.2,0.2,0.2), each replacement adds $\log(1.5)$. The next product then normalizes w normally. Adding the full $\log a(v)$ while storing raw w would charge the representative's scale twice.

An alternative is to normalize every propagated row and transfer every scale to the total. Benchmark that separately. It needs counts even for unchanged rows and changes the numerical inputs to existing consumers. In both implementations skip zero-count terms before taking logarithms. Keep zero-likelihood and nonfinite rows on the existing exceptional path. Never create a finite contribution by normalizing an impossible row to a uniform one.

**Exact scale accounting does not make an approximate shape replacement exact.** If v and w are proportional the correction preserves every subsequent product in real arithmetic. If only close, a later factor concentrated on a rare state can amplify the difference. Record score drift separately from normalization errors. Bit-identical raw merging, exact normalized products, proportional comparisons in floating point and tolerance-based folds need separate controls.

### Which counts enter the correction

A propagated message may be used on several domains. Initially allow scale-changing folds only where every consumer uses all charged positions exactly once, or where the consumer computes the correction locally for its active domain. Attach the correction to the same operand whose rows changed. Division must remove that operand's corrected total as well as its rows.

- For a child contributing to a vertex, exclude its no-data identity positions. Use its source row keys, accounting for edge changes. A parent's composition can give the wrong key for a child row.
- For an outside message, separate the observed child domain from inherited missing regions. [inherited_rows and unobserved_log_lh](../../packages/treetime/src/partition/marginal/sparse/forward.rs) consume different row views. The latter uses the **unpropagated** message towards the child. A correction on the propagated copy for positions skipped by the posterior product must not leak into that total.
- For a placement, account for the frame, the remote key and any mask restricting an arm. Use the corresponding reference view for substitutions, read-through deletions and insertions. If a message is reused under different masks, keep a temporary per-original-row scale difference until the active counts are known, or restrict that path to identical raw folds.
- The row-only helpers `propagate_rows` and `posterior_rows` for restricted output do not own the full likelihood total. Keep their accounting separate. Keep fitting input rows and branch-length-dependent objectives unchanged initially.

A useful alternative for stationary models is to compare shapes after dividing by $\pi^\top v$, because the conditional transition preserves this quantity. Under a long branch each propagated row approaches $(\pi^\top v)\mathbf{1}$. Two shapes can therefore converge while their raw magnitudes remain different. Test this alternative only with verified matrix orientation, positive finite weights and a fold comparison in the existing probability convention. It does not remove the need to account for different scales.

## Representation and intersection contract

A profile ID denotes all canonical rows of one table in a single message and row space. Each row is a vector over possible ancestral states. A message has a default ID, sorted disjoint half-open exceptional spans with IDs, a sorted explicit map, and the scalar. Compare like alphabets, row keys and probability spaces. Keep the dictionary local initially. Avoid a global hash table or cache keyed by transient node IDs.

Counts are derived data. Cache whole-domain totals if repeated use pays, with a defined node, mode, region and exclusion set. Never infer membership of a subset from an aggregate. The [composition index](sparse-composition-index.md) supplies integer counts, not the mapping from a message's rows to sites. A consumer must supply that mapping.

1. Merge sorted endpoints of the requested domain, masks and operand interval maps. Include the default portions. An identity mask takes precedence over its operand's stored interval. Use the original Fitch observation ranges and subtree no-data ranges for their respective semantics.
2. Form the ordered union of genuine explicit sites, edge changes, insertion changes and remote-key exceptions required by this operation. Resolve each side's reference label as in [candidate_sites](../../packages/treetime/src/partition/marginal/sparse/vertex.rs). Evaluate each exceptional position once. A label derived from the most likely state may be insufficient to reconstruct the key.
3. Count the remaining intersections through [PathSeq](../../packages/treetime/src/partition/marginal/sparse/path_states.rs) in States, Reference or Ancestral mode as appropriate. A single composition vector can serve both operands only where their reference keys agree. Where they differ, use genuine sparse changes or source-aware interval handling. A missing canonical key cannot be invented. Keep existing protected boundaries for unsupported mappings.
4. Accumulate by ordered tuple of input IDs and missing flags when profitable. Cache a product's rows and per-state normalizers for that tuple within one operation. Charge the original counts each time. Preserve the existing bound on stored factor entries at wide nodes. Stream the rest. Do not allocate a dense cross product of dictionaries.
5. Use whole-node counts minus disjoint charged subsets for the default when the domain matches. Check subtraction and coverage. Preserve inherited counts if still valid. A cache miss may use indexed interval queries. Never expand a range into consecutive point lookups, singleton events or explicit likelihood rows. Genuine explicit sites remain a distinct representation.

### Consumers that currently require boundaries

| Consumer | Present assumption | Change before removing the boundary |
|---|---|---|
| [visit_shared_pairs](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs) | The first position classifies an entire outside table by child missingness and subtree table. Outside explicit rows include the child's listed sites and edge changes. | Intersect outside and subtree layouts with observed child ranges. Count by pair and key. Retain the explicit alignment invariant until pairing explicitly merges both sides and changes. Verify edge objectives and [transition counts](../../packages/treetime/src/partition/marginal/sparse/transition_counts.rs). |
| [MissingRows::within](../../packages/treetime/src/partition/storage/sparse.rs) | Whole tables are inside or outside, and missing ranges never use the default. | Clip every intersecting span, include uncovered default pieces and exclude explicit rows from their counts. Keep the fast path for an unchanged complete restriction. |
| [unobserved_log_lh](../../packages/treetime/src/partition/marginal/sparse/forward.rs) | Missing tables can be selected by the first position. | On the missing domain sum $n_s\log(\pi^\top r_s)$ for every intersected profile including the default, plus explicit contributions. Do not add the message scalar again. |
| [msg_to_child and list_child_sites](../../packages/treetime/src/partition/marginal/sparse/forward.rs) | The output layout is refined by the omitted child's tables, mask and explicit sites. | Remove layout-only splits only after the three consumers above can reconstruct their required intersections. Preserve edge-key changes and child relabelling. |
| [SPR full products](../../packages/treetime/src/partition/marginal/sparse/placement.rs) | Division can recover small terms. Saturation uses the worst eligible divisor spread. | Preserve the existing log-space and saturation guards. Keep the same corrected propagated arm for multiplication and division. |

Pass the partition, relevant endpoint keys and a borrowed count view into edge pairing. Its current signature has no sequence reader. Compute the paired multiplicities once per fixed edge input and reuse them in the length solver. Avoid moving intersection work into every objective evaluation.

## Simplification at construction

Use one set of comparison and emission rules, with an explicit policy for normalized products, raw propagation and protected log products. Apply the rules in the output builder where possible. A standalone simplifier is useful as a test oracle and census tool.

1. Establish the final default first. Transform each distinct input table once on propagation. On multiplication evaluate the selected tuple once where reuse justifies caching. Preserve the original arithmetic and normalizer order for the provider-only comparison.
2. Compare all canonical rows against the default first, then against existing representatives. Start with bit identity including row keys. Keep zero-count rows available because subsequent products can read them. Hash exact row bits only when enough profiles justify it. Verify equality after a hash match.
3. For approximate merging use the [current probability rule](../decisions/sparse-fold-relative-tolerance.md), including zero matching only zero, on normalized shapes. Choose fixed representatives in increasing first-coordinate order with default preferred. Compare every candidate directly with its final representative. Approximate equality is nontransitive. Avoid all-pairs searches on fragmented messages. Benchmark a bounded candidate list or sorted scalar filter followed by a full comparison. Missing a permissible merge is safe.
4. Record the required correction from the original candidate to its final representative. Remap spans, omit default-equivalent spans where allowed and join adjacent spans with the same representative. Never join across a hole with different semantics. Drop unused IDs and rebuild the interval lookup once.
5. Reconsider explicit rows **after** interval remapping. Compare with the actual exposed profile at that position and the correct canonical key. Preserve sites needed for edge pairing, relabelling, state changes or unavailable references. Apply any raw scale correction once. Update cached multiplicities or invalidate them. An explicit override need not split the interval underneath it.
6. Keep the ordinary probability tolerance away from full products awaiting division. Initially allow only exact sharing and the existing spread-aware saturation rule there. Include propagated arms that can become divisors in a separate test category. An approximate replacement in a full product can invalidate later cancellation, even if the replacement is small in probability. Preserve the distinction between linear and log rows.

## Implementation order and checks

1. [Measure and simplify products](../reports/2026-12-31-sparse-streamlining-profile-and-group-folding.md). Shadow the current outputs, then test exact sharing with all consumer boundaries preserved. Start with temporary ordinary SPR products. Compare construction-time merging with a post-pass. If few rows disappear, report where layout constraints prevent merging.
2. [Simplify propagated rows](../issues/N-sparse-propagated-profile-merging.md). First merge identical raw rows. Then test proportional rows with explicit scale accounting on fully covered domains. Keep approximate folding disabled for the exact controls. Compare the benefit after one edge and over several consecutive edges with missing data.
3. [Remove accounting-only boundaries](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs). Implement indexed restriction, missing likelihood and paired counts against the old layout first. Run both consumers on identical messages. Only then allow mixed missing and observed intervals to share an ID, eliminate forced default-equivalent tables and relax explicit alignment where supported.
4. [Evaluate approximate merges](../issues/N-sparse-profile-merge-validation.md) independently after products and after propagation. Keep saturation, fold tolerances, search settings and fit settings fixed. Introduce no new default tolerance in this proposal. Retain a switch in the test harness for each mechanism.

For each stage run the [group tests](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_group_profiles.rs), [dense placement oracle](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_placement_dense.rs), sparse marginal and optimization tests. Compare against the same input messages before simplifying, including counted edge pairs, log totals, posteriors, objective values and slopes, fitted lengths, every candidate gain and accepted batches. Recheck rerooting and partition-specific state histories.

Include a constructed case with adjacent and disjoint ranges, one observed hole, one explicit exception, two source scales, unequal stationary frequencies and a child whose missing interval crosses a profile boundary. Repeat with a gapped root and overlapping insertions, a substitution before deletion, a site whose winning state differs from its Fitch key, and a zero-length edge. Verify the product of the original rows against the corrected representative under several independent outside factors. Divide each eligible arm out and compare with direct products. Include repeated propagation with no intervening evidence and a short edge where no merge should occur.

Use the [profile lifetime protocol](sparse-profile-lifetimes.md) and [primitive benchmark](sparse-likelihood-primitives.md) on mpox, SC2, Ebola and RSV A, one thread, matched builds, warmup and alternating repetitions. Record distinct tables, intervals, endpoints, explicit entries, count queries, retained bytes, peak memory and subsequent products by direction and node degree. Separate exact matches, proportional matches, tolerance matches and blocked merges. Report time for propagation, simplification, intersections, edge fitting, both passes and first-round search. Measure repeated fits separately. Compare products only, propagation only, both and neither on the same indexed baseline.

Exact controls require identical integer coverage and likelihood agreement within floating-point reduction error. For approximate trials report maximum and cumulative log-likelihood drift, rare-state odds, gain errors near the acceptance threshold, ranking changes and topology changes. A matching final round gain can hide compensating errors. Adopt a stage only when its memory or downstream time savings justify its own cost and the numerical comparison supports the intended use.
