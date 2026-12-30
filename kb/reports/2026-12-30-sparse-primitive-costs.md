# Where time goes in sparse likelihood operations

30 December 2026. First measurements for the [elementary operations investigation](../proposals/sparse-likelihood-primitives.md). [Machine-readable counts and median times by caller, operand count and operation](2026-12-30-sparse-primitive-costs/measurements.tsv).

**Start with the two-operand division product.** It consumes roughly a third of search time on mpox, SARS-CoV-2 (SC2) and Ebola. It is a good place to test both a faster range sweep and batched composition queries. In parallel, benchmark fixed-size four-state arithmetic on the rows already selected for evaluation. RSV A warrants a different priority, the cost of propagating four-state profiles in the length objective.

## Where the work happens

| Exclusive share of search | Mpox | SC2 | Ebola | RSV A |
|---|---:|---:|---:|---:|
| Find, sort, label and match candidate sites | 7.8% | 9.9% | 3.6% | 12.4% |
| Build range layout, boundaries and eager groups | 14.9% | 11.4% | 24.7% | 1.1% |
| Consume groups and handle iterator overhead | 5.2% | 2.4% | 2.3% | 0.2% |
| Count letters in ranges | 11.2% | 14.7% | 17.0% | 3.5% |
| Evaluate and normalize grouped rows | 20.3% | 12.0% | 12.6% | 1.1% |
| Fold and store grouped rows | 4.6% | 3.8% | 4.0% | 0.3% |
| Evaluate, fold and store explicit candidates | 14.9% | 7.5% | 3.4% | 6.4% |
| Set up products, log tables, defaults and output indexes | 3.2% | 4.9% | 5.7% | 0.8% |
| Prepare vertex observations | 1.9% | 0.7% | 2.2% | 0.5% |
| Set up transitions and propagate walk messages | 3.1% | 3.9% | 4.4% | 2.4% |
| Collect shortlist rows, excluding counts | 0.1% | 0.5% | 0.4% | 0.9% |
| Parsimony walk | 2.4% | 4.4% | 4.8% | 3.9% |
| Fit and score lengths | 5.8% | 19.0% | 9.2% | 61.7% |
| Other search work | 4.6% | 4.9% | 5.7% | 4.7% |

The first table uses detailed timings. The following view groups the same time by caller. It excludes work outside vertex products, including most fitting. Do not add the two tables.

| Caller, including work inside its vertex products | Mpox | SC2 | Ebola | RSV A |
|---|---:|---:|---:|---:|
| Full log product | 18.8% | 4.9% | 5.7% | 1.4% |
| Direct outside product | 17.0% | 7.3% | 8.7% | 10.0% |
| Divide out a target | 29.9% | 37.6% | 33.6% | 3.9% |
| Score attachment | 15.4% | 15.3% | 23.1% | 8.2% |
| Gather shortlist rows | 1.2% | 1.8% | 2.7% | 3.4% |

Mpox has a particularly long tail. Just 330 full products and 253 direct outside products with at least eight operands take 18.1% and 14.3% of search respectively. That is **583 of 45,205 calls accounting for about 32% of search time**. Keep wide products in the benchmark even when optimizing for the two-operand case. A direct outside product can be wide when the walk needs only one target at a polytomy.

### Why folding alone has a small effect on runtime

[Division](../../packages/treetime/src/partition/marginal/sparse/placement.rs) constructs an outside message by removing one target from a log product. The inputs already include the target's evidence. A large number of sites return to a shared row after division. Each still pays for lookup, arithmetic and normalization. For example, mpox divisions evaluate **8,545,197 explicit candidates and retain 44,417**. That is 99.5% folded. Evaluating those candidates alone takes about 11% of the search. SC2 divisions evaluate 284,747 ranged groups and retain 68,425. The group counts, arithmetic and normalization precede the fold.

On Ebola, 175,356 of 338,902 evaluated groups represent one site after listed positions are excluded. About 42% of evaluated group rows have positive counts. A singleton carries the full cost of four row calculations plus range counting. However, these groups are only identified after a substantial amount of work. The sweep over sorted boundaries alone takes about 18% of the search. I would defer converting singletons to explicit sites. First try reducing the work per range while preserving the grouped layout. Zero-count rows may still be consulted by subsequent products, so skipping them requires an independent correctness argument.

On mpox, **1,500,495 of 3,381,207** group queries, including shortlist collection, come after the [grouping budget](../../packages/treetime/src/partition/marginal/sparse/message.rs) runs out. Of these, 834,263 come from full products and 642,602 from direct outside products. This is why a clock around iterator construction misses work. The corresponding counts for SC2, Ebola and RSV A are 8,646, 0 and 2,737. The budget bounds temporary storage. Measure repeated factor patterns in the streamed spans before changing it.

### What to benchmark next

1. **Range sweep and composition.** The current sweep sorts endpoints and then looks up missingness and table membership again at each change. Replay the common two- and three-operand cases with tagged boundaries that directly identify the active factor. Preserve exclusion and layout-only boundaries. Compare against the general sweep. Separately, batch the letter counts of disjoint groups through one ordered [path traversal](../../packages/treetime/src/partition/marginal/sparse/path_states.rs), measuring setup and the break-even number of groups. Keep literal insertion counting local and leave all spans ranged.
2. **Four-state products.** On mpox, grouped arithmetic plus explicit evaluation consumes about 35% of the search. Benchmark log conversion, four-state normalization and the full two-factor multiply or divide on the same rows. Compare occupied and unoccupied rows, full log products, division by tiny probabilities and the current folding rule. The measured evaluation time includes data access and temporary storage. A faster exponential alone can save only part of this time.
3. **RSV fitting and state access.** Ridge trials that vary two lengths at fixed sum take 32.3% of search. Scores without overrides take another 13.1%. Preparing the single-arm contributions takes 11.8% and the solver itself takes 3.3%. Benchmark the [propagated row and likelihood loop](../../packages/treetime/src/partition/marginal/sparse/placement.rs) with four-element stack storage, direct matrix-vector products and reuse of the unchanged arm. Include setup per fit. The separate fixed-arm experiment was not enabled here. For the walk, relabelling candidate sites alone takes 10.0% of RSV search, considerably more than sorting them. Profile the ordered sequence read first.

## How much work a group represents

| Work in one search | Mpox | SC2 | Ebola | RSV A |
|---|---:|---:|---:|---:|
| Vertex products including shortlist | 45,205 | 15,483 | 10,097 | 17,607 |
| Group specifications evaluated | 3,357,156 | 443,286 | 338,902 | 148,372 |
| Groups with one represented site | 1,407,575 | 108,060 | 175,356 | 35,441 |
| Groups folded into the default | 1,647,625 | 258,478 | 105,961 | 56,667 |
| Composition queries including shortlist | 3,381,207 | 458,510 | 357,042 | 172,019 |
| Intervals in those queries | 8,993,827 | 974,755 | 1,185,393 | 290,340 |
| Explicit candidate positions evaluated | 9,120,534 | 775,679 | 242,597 | 2,713,751 |
| Explicit positions retained | 260,132 | 134,663 | 39,771 | 1,108,278 |
| Ridge row evaluations | 1,084,574 | 562,132 | 127,973 | 9,660,226 |

| Nanoseconds per unit | Mpox | SC2 | Ebola | RSV A |
|---|---:|---:|---:|---:|
| Range count per group | 512 | 855 | 923 | 2,197 |
| Evaluate all four rows per group | 933 | 726 | 719 | 779 |
| Fold and account per group | 211 | 225 | 226 | 250 |
| Explicit row including fold | 252 | 259 | 270 | 258 |
| Ridge trial per row | 365 | 360 | 370 | 360 |

An explicit row here includes evaluation and folding after candidate enumeration. A grouped product evaluates all four rows, carries counts and can represent many disjoint spans. Per-group and per-site costs therefore answer different questions. These ratios are elapsed time divided by work in whole searches. They include cache effects and the mixture of product sizes.

## Checks and limitations

I ran one warm-up on the original test executable, then three interleaved repetitions each of the untouched baseline, summary mode and detail mode on each input. Summary and detail use the same executable. Each repetition starts from the same fitted tree. The order was baseline/summary/detail, detail/summary/baseline and summary/baseline/detail. The table gives median search seconds with the range in parentheses. The uninstrumented harness rounds times when printing them.

| Input | Baseline, s | Summary, s | Detail, s | Candidates | Accepted | Gain |
|---|---:|---:|---:|---:|---:|---:|
| Mpox | 14.10 (14.00–14.80) | 14.12 (14.06–14.14) | 15.44 (14.33–15.74) | 11 | 1 | 3.917 |
| SC2 | 2.40 (2.40–2.50) | 2.60 (2.36–2.63) | 2.69 (2.46–2.70) | 18 | 7 | 46.208 |
| Ebola | 1.80 (1.80–2.00) | 1.89 (1.87–1.96) | 1.93 (1.86–2.00) | 9 | 4 | 2.596 |
| RSV A | 10.80 (10.70–10.80) | 10.73 (10.55–11.02) | 10.91 (10.76–10.92) | 35 | 14 | 19.548 |

The reported candidate count, best gain, chosen and accepted counts, rejection summary, batch gains and final gain matched across repetitions and modes. This checks the printed round summaries. It does not compare every candidate's unrounded likelihood. Work counts are deterministic across repetitions of each mode. Relative to the displayed baseline medians, detail ran about 9.5% slower on mpox, 12% on SC2, 7.5% on Ebola and 1% on RSV A. Summary differed by about 0%, +8%, +5% and −1%, respectively. These ratios also include machine variation and rounding. The detailed clock includes per-group timer and counter overhead. Use summary for broad attribution and detail for ranking components within it. Small differences between builds are within timing variation.

A separate uninstrumented run of each input used Linux perf at 699 Hz on user cycles with LBR call chains. Between the first and last sampled placement frames, roughly 46% of RSV samples included `rows_log_lh`, and about 14% landed directly in symbols containing `gemv`. On mpox about 8% landed in range-position lookups and 4% in shared-profile indexing. These provide an independent check on the broad priorities. Stack shares overlap, and symbol names can include generic arguments. They are not added to the exclusive clocks.

## Marginal passes

One separately timed fresh pass per dataset with detail enabled. Elapsed milliseconds are inclusive of work in each direction. The remaining time includes setup and teardown outside those directions.

| Dataset | Backward, ms | Forward, ms | Whole pass, ms |
|---|---:|---:|---:|
| Mpox | 50 | 1,393 | 1,448 |
| SC2 | 15 | 104 | 121 |
| Ebola | 13 | 81 | 95 |
| RSV A | 69 | 434 | 511 |

The forward pass accounts for 96% of the mpox update. Across that update 694,760 groups were evaluated, with 498 ms spent on their four-row evaluations, 248 ms on the boundary sweep and 185 ms on counts. A reusable improvement to grouped products would therefore help the pass too. On RSV A, explicit candidates take 168 ms across both directions.

## Increasing the width of an indel

I reused the [six-tip paired rooting fixture](2026-12-30-sparse-insertion-expansion.md#paired-rooting-experiment) with exact folding. The internal run in A and B repeats ACGT. C through F have gaps there. The same four flanking letters on each side keep terminal filling out of this test. Each rooting reconstructs Fitch independently. These are single measurements to test scaling. Compare lengths within each rooting, since the two searches visit different candidates.

| Root | Bases | Search, ms | Group rows evaluated | Literal letters presented to counts | Parsimony, ms |
|---|---:|---:|---:|---:|---:|
| X | 100 | 2.92 | 500 | 7,100 | 0.01 |
| X | 10,000 | 5.44 | 500 | 710,000 | 0.01 |
| X | 1,000,000 | 243.07 | 500 | 73,000,000 | 0.01 |
| Y | 100 | 2.49 | 392 | 15,200 | 0.04 |
| Y | 10,000 | 9.32 | 392 | 1,520,000 | 2.27 |
| Y | 1,000,000 | 850.57 | 392 | 152,000,000 | 386.44 |

**Likelihood rows stay compact, but the range query still scales with width.** Both searches and both passes had zero candidate events, zero explicit evaluations and zero relabelled candidate positions at all three widths. In the marginal update the grouped row counts stayed at 32 for X and 44 for Y. These counters do not detect every possible temporary allocation.

At a million letters on Y, search spends 386 ms in parsimony, 271 ms counting groups and 184 ms preparing vertex observations. On X, group counts and vertex preparation take 123 and 114 ms. The [literal slice reader](../../packages/treetime/src/partition/marginal/sparse/path_states.rs) walks indel payloads many times. Its counter includes deletion and insertion slices. For long literals, benchmark an index built once per source, including canonical coverage for the gap check. Keep the cheap local scan for short stored insertions. The [parsimony key](../issues/M-sparse-insertion-walk-keys.md) also needs interval changes so a pure insertion can be counted by length while preserving the original masking and split semantics.

This is a cost breakdown on fixed single-partition workloads. The counters measure logical operations and lengths of data visited. They do not measure allocator bytes, exact numbers of floating-point instructions or cache misses. The isolated arithmetic and batched count comparisons are follow-up experiments. No production likelihood calculation or search decision was changed.

## How to reproduce

The measurements use revision `8736b4ffd` plus the test instrumentation in this change, rustc 1.99.1, the repository release profile and an Intel i5-1145G7. No new search or folding policy was enabled. I used the four fitted trees from the preceding insertion review under `.out/claude-night`. The two 500-tip alignments also occur under `.out/bench-large/folding`, but their fitted Newick files differ. Keep the tree fixed when comparing results.

| Directory | SHA-256 prefix of aln.fa | SHA-256 prefix of opt_pars.nwk |
|---|---|---|
| ebola_362 | e340f88022772c | 80b95de3fd775f |
| ncov_500 | 02a3158567974b | ee9a8f88644bfd |
| mpox_500 | dfdce78b4d0ed8 | 6c27cf9aaadec3 |
| rsv_a_1000 | 2159587f0ca9f2 | 0c215aa3c862c4 |

Build the library tests with `cargo test --release -p treetime --lib --no-run` and set `TEST_BIN` to the executable printed by Cargo. The [ignored harness](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_rounds_data.rs) reads one partition, JC69 and terminal gap filling. Default folding uses an absolute tolerance of 1e-8, with the additional log-space limit of 1e-3. Zero-arm fitting is enabled, with four fit rounds. Use one file per invocation and combine only like repetitions.

```bash
export SPR_DIR="$PWD/.out/claude-night/mpox_500"
export RAYON_NUM_THREADS=1 SPR_ROUNDS=1 SPR_RADIUS=10 SPR_SLACK=0
export SPR_SHORTLIST=3 SPR_MIN_GAIN=0.001 SPR_EXACT=0 SPR_ZERO_ARMS=1
for mode in summary detail; do
  for trial in 1 2 3; do
    SPR_PRIMITIVES="$mode" timeout 300 "$TEST_BIN" --ignored --nocapture \
      --test-threads 1 measure_rounds_on_data >"$mode.$trial.log" 2>&1
  done
  python3 dev/bench/sparse_primitives.py "$mode".*.log
  python3 dev/bench/sparse_primitives.py --by arity "$mode".*.log
done
SPR_PRIMITIVES=detail timeout 300 "$TEST_BIN" --ignored --nocapture \
  --test-threads 1 measure_primitive_pass_on_data >pass.log 2>&1
python3 dev/bench/sparse_primitives.py --by kind pass.log
```

The [timer](../../packages/treetime/src/partition/marginal/sparse/primitive_profile.rs) is compiled only into library tests. The search session includes constructing the path readers, searching all prunes and selecting candidates. It ends before applying moves. The pass session reruns a fresh marginal update on the loaded tree inside a one-worker Rayon pool. The timers are thread-local. A parallel search would require aggregating worker measurements.

### Reading the measurements

- Every clock switch charges elapsed time to one operation. Returning from a nested call resumes its caller. Times for `Fit`, `Product`, `Groups`, `Pass` and `Other` are residuals after the more specific timed operations. Count-only records have zero time. Medians of shares are calculated per operation across runs and can sum to slightly more or less than 100%.
- In summary mode, `Groups` includes group iteration, range counting, evaluation and retention. In detail mode, `Counts` times a query for a group, including the calls from shortlist row collection. `Evaluate` covers all four state rows, log products, normalization and the temporary vector. `Retain` includes the fold decision, multiplicities, log-likelihood accounting and storing a retained table. `Index` covers final table assembly. `Gather` collects rows for fitting.
- `Boundaries` collects, sorts and deduplicates endpoints. `Sweep` resolves the active factors and groups spans while the grouping budget lasts. `Grouped` counts the eager groups. Subtract its units from the number of `Counts` calls for the remaining streamed specs. Their iterator and factor work is charged to `Groups` or `Gather`. The sum of the two paths matters when comparing alternative enumeration algorithms.
- `Explicit` covers lookup, arithmetic, normalization, folding and insertion per candidate position. `Events` counts inputs to the candidate sort. `References` counts potential slots, including those filled by earlier events. `Literal` counts the length of stored slices presented to the composition counter, before excluding listed sites. It excludes root block reads, source discovery and other sequence walks. `PathNodes` counts path loop iterations, including the final exhaustion check.
- `Ridge` evaluates trials with two transition overrides. `Trials` covers scores without overrides. `Contributions` constructs single-arm contributions, `Solver` runs the edge solver. `Transition` covers walk transition setup and `Propagate` covers propagation of both shared and explicit rows. Its unit count covers only explicit rows. Use time per message for comparing propagation across layouts.
- Product arities 4 and 8 group 4–7 and 8+ operands respectively. For the kind and arity views, calls and units count product entries and their operands. Work outside a vertex product is reported separately. The backward and forward pass totals include direct message calls outside vertex products.
