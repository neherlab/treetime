# Making elementary sparse likelihood operations cheaper

> [!NOTE]
> The [initial breakdown](../reports/2026-12-30-sparse-primitive-costs.md) predates the index and scalar scoring. Use the [updated profile](../reports/2026-12-31-sparse-streamlining-profile-and-group-folding.md) to select replay workloads. Allocation traffic, four-state arithmetic and fitting remain separate questions.

Investigation plan, 2026-12-30. Starting revision `eb39639d5`. The local experiment with fixed products in branch fitting is a separate variant.

**First measure the cost of one vertex product.** Find out how much time goes into evaluating four numbers, how much goes into deciding which four numbers to evaluate, and how much goes into storing the answer. Then make the expensive operation cheaper for every caller. Hold the tree, candidate set, search policy, folding rule and number of workers fixed.

The immediate users are the marginal passes, SPR walks and branch fitting. Faster primitives would also make wider neighborhoods, extra partitions and joint length fits more affordable. Local-first search, cross-prune caching, changing slack and parallel search are separate experiments.

The [separate investigation of profile lifetimes](sparse-profile-lifetimes.md) asks how the number of rows changes with tree size, missingness and distance from the originating event. Both studies can share the same product counters.

## Ranges must stay sparse

**Every production path, including every fallback, must evaluate a range through shared rows and multiplicities.** Never expand a range into explicit sites, repeatedly call a single-site evaluator across it, or manufacture a sequence of singleton intervals to do equivalent work. This applies to short ranges, unusual alphabets, numerical edge cases, deletions, failed fast paths and exhausted scratch budgets. Only genuine site-specific evidence warrants an explicit entry. Dense expansion is permitted solely as an independent correctness oracle in tests.

A local scan of an [already stored insertion slice](sparse-range-composition.md#stage-1-index-the-literal-sources) to obtain letter counts is allowed. Record bytes scanned separately from point queries. The result remains a range with shared rows and counts.

A failed arithmetic shortcut retries the same shared row in log space and applies its count once. A failed layout shortcut returns to the general range algorithm. Split intervals only where evidence or the required layout changes. If no efficient range algorithm is available, leave that optimization out.

**Scaling regression test.** Vary one interval from 100 to 10,000 to 1,000,000 positions with a fixed number of boundaries, fixed edit count, state alphabet, occupied letters and explicit exceptions. Include a long deletion and force each fallback. Prepare input and composition indices outside the timed operation. Check that widening the interval adds no explicit entries, singleton queries, profile evaluations or per-position scratch storage. Count operations as well as inspecting the output so a transient site loop cannot pass by recompressing its result. Separately vary the number of boundaries at fixed total length.

## Evidence and priorities

[Earlier profiles](../reports/2026-12-30-spr-review-fixes.md#where-the-time-goes-now) put `combine_messages` at 38% of whole-run samples on SC2 and 57% on mpox. On RSV, `rows_log_lh` alone accounted for 32%. These shares are inclusive, and the mpox run used an older fold. Refresh them before projecting savings. [Downward table merging](../reports/2026-12-30-spr-stored-groups.md) improved the retained representation. Its output counts say little about the cost of evaluating a group that is immediately discarded.

| Order | Question | Primary unit | First comparison |
|---|---|---|---|
| 1 | Which part of a product dominates? | µs/product by kind | Complete product versus isolated phases |
| 2 | What does a normalized four-state row cost? | ns/evaluated row | Current log arithmetic, fixed-size log arithmetic, guarded probability arithmetic |
| 3 | What does it cost to describe and count ranges? | ns/input boundary and ns/group | Current event sort versus a merge of sorted inputs |
| 4 | How much state reconstruction does a query require? | ns/query and edges traversed | Per-group walk versus batched range counts |
| 5 | What does a transition cost? | ns/matrix and ns/propagated row | Matrix construction, generic matvec and four-state matvec separately |
| 6 | How much work does a length trial require? | ns/row/trial and µs/fit | Full row evaluation versus fixed-arm products, including setup |

Run the existing fitting experiment alongside the product investigation. Choose subsequent work using measured exclusive time and the fraction of calls eligible for each change.

## Establish a reproducible baseline

Use the [ignored round harness](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_rounds_data.rs) on the fitted 500-tip seed 1 SC2 and mpox trees. The local input directories are `.out/bench-large/folding/ncov` and `.out/bench-large/folding/mpox`. Each needs both `aln.fa` and `opt_pars.nwk`. Check the files and require the printed round summary because the harness can return successfully without loading a tree. The harness uses JC69. Add RSV A 1,000 for explicit rows and Ebola 362 for a smaller control from the [rounds report](../reports/2026-12-29-spr-rounds.md).

From the repository root, build once with `cargo test --release -p treetime --lib --no-run`. Set `TEST_BIN` to the resulting library test executable. An example fixed first round is

```bash
SPR_DIR="$PWD/.out/bench-large/folding/ncov" RAYON_NUM_THREADS=1 \
SPR_ROUNDS=1 SPR_RADIUS=10 SPR_SLACK=0 SPR_SHORTLIST=3 SPR_MIN_GAIN=0.001 \
timeout 300 "$TEST_BIN" --ignored --nocapture --test-threads 1 measure_rounds_on_data
```

- Record commit, local diff, compiler and build flags, CPU, input hashes, seed, model, fold and fit settings. Compare clean baseline, fixed-arm experiment alone and each new variant separately. Use the [current probability and log rules](../decisions/sparse-fold-relative-tolerance.md).
- Run serially with one worker. Warm up once, then alternate baseline and variant for at least three paired runs. Report median, spread and any incomplete runs. Keep the five-minute initial cap per invocation. Separate loading, fitted pass, search, application and verification. Never charge compilation to a round.
- Collect a sampling profile separately, for example with `perf record --call-graph lbr` where available. Separate self time from inclusive time. A profile of the test process includes loading and passes. Attribute samples by caller. Use `perf stat` for cycles, instructions, branch misses and cache misses when available.
- Use a separate diagnostic build for counters. Aggregate per thread and emit once per phase. Avoid timers and logging inside row loops. Time batches of operations on captured inputs. Repeat the uninstrumented baseline to quantify instrumentation overhead.

## First deliverable — a cost breakdown

[Measurement issue](../issues/N-sparse-product-cost-breakdown.md). Classify at the caller, before entering [vertex_product_inner](../../packages/treetime/src/partition/marginal/sparse/vertex.rs). Separate backward, forward, ordinary SPR outside, wide full log product, target division, terminal attachment score and shortlist row collection. Count fitting separately. Split by actual operand count (one, two, three, four to seven, eight or more), alphabet and partition. Track the largest polytomies separately so one vertex cannot hide the rest of the distribution.

For each class collect the following quantities.

| Phase and source | Counters |
|---|---|
| [Candidate sites](../../packages/treetime/src/partition/marginal/sparse/candidate_sites.rs), `finish` | Input events by origin, unique positions, reference slots filled and allocated, repeated positions |
| [Range layout](../../packages/treetime/src/partition/marginal/sparse/vertex.rs), `with_group_specs` | Factor layers, layout-only layers, missing intervals, exclusions and temporary range copies |
| [Group enumeration](../../packages/treetime/src/partition/marginal/sparse/message.rs), `group_specs` | Endpoints, spans, distinct factor selections, specs emitted before and after the grouping budget runs out, missing-only versus ranged or mixed inputs |
| `counted_groups` and [PathStates](../../packages/treetime/src/partition/marginal/sparse/path_states.rs) | Count calls, ranges per call, listed positions excluded, ancestor edges traversed, substitutions and indels examined, range fragments created |
| `combine_messages`, `Operand::log_row`, `ProfileSpace::normalize` | Default, ranged and explicit rows evaluated, occupied rows, operand log conversions, normalization calls, multiply versus divide, sparse correction versus full product |
| Output assembly in [message.rs](../../packages/treetime/src/partition/marginal/sparse/message.rs) and [storage](../../packages/treetime/src/partition/storage/sparse.rs) | Groups folded, forced, merged and retained, explicit rows retained, allocations and bytes by type, range index entries |
| [Propagation and fitting](../../packages/treetime/src/partition/marginal/sparse/placement.rs) | Transition constructions, rows propagated, arms varied, objective evaluations, fits completed and setup bytes |

Count a four-letter table as four evaluated rows if all four were constructed, even when only one has positive multiplicity. Report represented nucleotide sites separately. Much of `group_specs` is lazy. Timing iterator creation alone misses work performed when the caller consumes it.

For each dataset publish calls, work per call, exclusive time, share of the round and estimated eligible share. Use the measured distribution to replay typical and upper-tail cases. Include empty layouts, many short disjoint intervals, long deletions, overlapping missing children, saturated rows and many explicit sites. Follow the batching and `black_box` approach in [marginal_scaling.rs](../../packages/treetime/benches/marginal_scaling.rs). Keep private functions accessible through an in-crate test harness. Prepare inputs outside the timed loop. Include output allocation when measuring a complete operation and report scratch-space setup separately.

## Experiments

### A. Products, normalization and output

[Arithmetic issue](../issues/N-sparse-four-state-products.md). In [message.rs](../../packages/treetime/src/partition/marginal/sparse/message.rs) even probability output normally starts from log inputs. Measure input transformation, row arithmetic, [softmax and log normalization](../../packages/treetime-utils/src/array/softmax_with_log_norm.rs), fold comparison and output construction separately. Include the cost of converting entire operand tables before knowing which rows are used.

1. Specialize the four-state log calculation using fixed-size storage and the same summation order. Keep the generic path for other alphabets. Measure whether avoiding temporary arrays and dynamic dispatch matters before introducing more numerical paths.
2. For two and three probability operands with multiplication only, trial direct component products, optional prior, sum, normalization and log of the sum. Missing factors contribute one. Count eligible rows and log-space retries per shared row. Detect loss of positive components, including subnormal intermediates, even if the total stays positive. Recompute each unsafe shared row once from its original inputs in log space, preserving its ranges and count. Preserve zero, impossible and nonfinite behavior. Leave division and wide log products on the existing path.
3. In [Walk::attachment_log_lh](../../packages/treetime/src/partition/marginal/sparse/placement.rs) only the scalar survives. Test a shared evaluator that accumulates the same normalizations while omitting unused output probabilities, fold checks and range indexing. Keep explicit-site accounting, prior, operand totals and missing evidence. Compare every score with the complete product. The [previous all-rows experiment](../reports/2026-12-29-spr-rounds.md) shows why materializing row sets for every score can erase a gain.
4. If allocation dominates, measure pre-sizing and reusing scratch vectors for one evaluation at a time. Include reset cost, peak capacity and recursion depth. Ensure a carried message owns everything needed after the scratch space is reused.

### B. Range refinement and counting

[Range issue](../issues/N-sparse-missing-patterns-enumerated-before-profile-folding.md). Benchmark layout, counting and numerical products independently by replaying the same boundaries and selections.

- For two or three factors, merge their sorted interval indices and missing masks with cursors. Process coincident endpoints together. Include excluded ranges and any layout-only layer. Compare the exact site-to-factor mapping against the existing event sort.
- Preserve the benefit of grouping disjoint spans that have the same factor selection. A faster sweep can lose overall if it normalizes more rows. Compare spans, unique groups, allocations and total product time. Keep the general implementation for wide nodes.
- Feed sorted spans with group IDs into one count traversal. Accumulate by group and state, skipping listed sites exactly once. Compare against the current per-group counts. Preserve the distinction between range evidence and explicit positions throughout.
- For wide products, first measure missing-only patterns and budget exhaustion. The [missing-factor investigation](sparse-fold-missing-factors.md) explains why dropping a folded group's normalization or adding independent corrections needs separate justification.

### C. State access and explicit sites

[State query issue](../issues/N-sparse-state-query-cost.md). In [PathStates::overrides](../../packages/treetime/src/partition/marginal/sparse/path_states.rs), distinguish ordinary, reference and ancestral reads. Measure depth, effective edits encountered, untouched queries, fragments and allocated bytes. Compare sorted position lookup, one interval and a batch of disjoint intervals on the same node.

Measure the existing edge span filter, try merging sorted event streams in `CandidateSiteEvents::finish`, and evaluate [batched range composition](sparse-range-composition.md) across groups. Preserve the precedence of `insert` and `or_insert` at equal positions. Reuse existing root counts. Consider a bounded intermediate composition index only if deep walks still dominate. Include build time, memory, invalidation after edits and query count needed to break even. Test substitutions preceding a deletion, sequence gained below a gap, ambiguity and positions excluded by the explicit list.

### D. Transition and objective arithmetic

[Propagation and fitting issue](../issues/N-sparse-transition-and-fit-cost.md). Time [GTR::expQt](../../packages/treetime/src/gtr/gtr.rs) separately from `propagate_into`, `propagate_variables` and `map_dis`. Benchmark both matrix orientations, one vector and batches sharing a transition. Compare the generic matrix-vector call with an explicit four-state loop. Include indexing, copies and construction of propagated messages.

For `rows_log_lh`, measure fixed-product preparation, trial evaluation and complete fits with one varying arm and with two coupled arms. Compare the current experiment against recomputing all arms at the same trial lengths. Report break-even trials per fit, scratch bytes and changes in objective ordering. Include short fits and rejected candidates.

If transition arithmetic is cheap enough, separately measure objective plus gradient using derivatives of the same transition convention. For a fixed generator the derivative is Q times P(t), including the appropriate rate scaling. Reuse products of the other arms without division by possibly zero entries. Compare against finite differences at interior lengths and one-sided differences at zero. Compare cost per converged fit before changing optimizers. The [single-edge evaluator](../../packages/treetime/src/optimize/likelihood.rs) already exposes derivatives.

## Validation and decision

Run the [group tests](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_group_profiles.rs), [path-state properties](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_prop_path_states.rs), [dense marginal oracle](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_dense_oracle.rs) and [dense SPR oracle](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_placement_dense.rs). Include exact and production folds, nonuniform frequencies, mixed partitions, short branches and underflow followed by division. Compare counts and coverage exactly. Track worst row, log normalization, candidate gain and derivative discrepancies. Account for the [known edge-objective offset](../issues/N-optimize-dense-sparse-edge-contributions-differ-by-a-constant.md) when comparing different representations. Compare absolute tree likelihoods independently.

Report each change in isolation, then together. If a primitive consumes fraction f of total time and speeds up by a factor k, its projected whole-run time ratio is 1 − f + f/k. Use exclusive time for the eligible calls. Check the projection against the fixed round, candidate ordering and a full optimization with matched settings. Investigate changed ties, accepted moves or fitted lengths before drawing conclusions. A useful result can be a faster reusable operation with a small current end-to-end effect. Document which workload benefits and the cost of maintaining an extra path.

**First decision.** Produce the breakdown and two isolated comparisons on the same captured inputs — four-state normalization and batched range counting. Choose the first production change from those results and the independent fit experiment. Record the data in a dated KB report, including negative results.
