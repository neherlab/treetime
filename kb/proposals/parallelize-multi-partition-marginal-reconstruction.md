# Parallelize multi-partition marginal reconstruction

The CDS loop in `packages/treetime/src/ancestral/aa.rs` processes one CDS at a time with one random stream. Sequence partitions also use a serial map in `packages/treetime/src/partition/set.rs`. The graph scans in `packages/treetime-graph/src/schedule_scan.rs` already use Rayon.

A measurement on the `nextstrain/mpox` `hmpxv1` bundle (179 coding sequences) found about 8.7 GB peak resident memory with all partitions resident and 0.74 GB with one at a time. The outputs matched byte for byte. This historical comparison explains the memory constraint; it does not establish a limit for the current implementation.

> [!IMPORTANT]
> **Investigation required.** Measure throughput and peak memory with inner scans and concurrent partitions. The two limits below are proposals.

## Design axes

### Axis A: outer parallelism model

- A1. Sequential loop (current). One partition at a time.
  - Pros: simplest, lowest memory, deterministic.
  - Cons: single core for the outer loop; no throughput gain across partitions.
- A2. Bounded outer concurrency with rayon over partitions. Process up to `OUTER` partitions concurrently.
  - Pros: partitions can share idle cores; at most `OUTER` reconstructions run at once.
  - Cons: concurrent sampling needs a rule for draw order (see Axis C).
- A3. Unbounded `par_iter` over all partitions.
  - Pros: trivial to write.
  - Cons: resident partitions scale with concurrency up to the CDS count, reintroducing the memory blow-up that sequential execution avoids. Rejected.

### Axis B: thread-budget knobs

- B1. Single knob `-j` (total threads), outer concurrency fixed.
  - Pros: one number to reason about.
  - Cons: cannot separate partition concurrency (memory and determinism) from per-partition CPU.
- B2. Two knobs: `-j` = total thread budget; `--jobs-for-partitions` = `OUTER` (outer concurrency), with `1 <= OUTER <= -j`. Inner threads per partition is about `-j / OUTER`.
  - Pros: `OUTER` becomes an independent memory-and-determinism knob; `OUTER=1` yields deterministic output while inner threads still use all `-j` cores; `-j` caps total CPU.
  - Cons: two numbers; the inner scans need the correct thread budget.
  - Oversubscription rule: clamp so `OUTER * inner <= -j <= cores`. Expressing both knobs as a factorization of the budget makes oversubscription structurally impossible.

### Axis C: RNG and determinism strategy

Applies only to `--sample-from-profile=root|all`; argmax draws nothing and is always deterministic.

- C1. Assign random draws in worker completion order, non-deterministic under `OUTER > 1`. `OUTER=1` (or `-j 1`) processes partitions in fixed order and is byte-identical to the current sequential output.
  - Pros: simplest to build and maintain; deterministic mode available on demand; no change to the numerical core.
  - Cons: sampled sequences vary run to run when `OUTER > 1`. Requires documenting the contract and recording a decision.
- C2. Per-partition seeded RNG from `(seed, cds_name)`, deterministic at any `OUTER`.
  - Pros: reproducible even in parallel.
  - Cons: changes the exact sampled bytes versus today (independent streams instead of one ordered stream), so it is a one-time reproducibility-baseline change requiring consent. Needs a little more plumbing than C1.
- C3. Counter-based seekable RNG (for example ChaCha with word-position seek), exact-parallel. Precount draws per node, prefix-sum to per-draw offsets, sample in parallel by seeking.
  - Pros: full parallelism with output identical to a single ordered stream.
  - Cons: much more complex. Each logical draw must consume a fixed number of RNG words, which requires verifying the categorical sampler is inverse-CDF rather than rejection based. Matching today's exact bytes also requires the current RNG to be seekable and fixed-width.

### Driver and inner parallelism

A CDS-specific driver can separate preparation from ordered sampling and output. A shared driver could also schedule dense and sparse updates, but discrete traits have different inputs and outputs. Compare a single pool with separate pools whose total size stays within the thread budget. Keep likelihood sums in input order.

[kb/issues/N-ancestral-partition-updates-run-in-sequence.md](../issues/N-ancestral-partition-updates-run-in-sequence.md)
