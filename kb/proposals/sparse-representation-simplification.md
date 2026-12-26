# Phase 4 — Treat isolated unknown observations as ambiguous sites

## Decision

Classify observations before constructing partial groups. A single unknown
at a tip permits every canonical state. Its likelihood vector is all ones
for any alphabet. Propagation preserves that vector, so the parent can
omit the factor exactly. A normalized uniform vector would change the log
likelihood unless its normalization were also carried.

For example, with sibling observations A and N the parent evaluates the
propagated A profile once. With A and R it multiplies the propagated A
and R profiles. Both cases use the same candidate-site loop. Only the
second needs a stored vector for the ambiguous factor.

## Implementation

1. Keep the original observations and coverage masks. A one-position run
   of missing coverage at a tip qualifies if the observation is unknown
   and the parent has data and a canonical reference label. A gap, an N
   adjacent to a gap in the same run, and longer missing intervals retain
   their range representation. Internal nodes retain their coverage rules.
2. At the first [backward merge](../../packages/treetime/src/partition/marginal/sparse/backward.rs),
   look up the parent label in the [Fitch count tree](../../packages/treetime/src/partition/marginal/sparse/counts.rs).
   The tip run already defines both interval boundaries. Register the
   position alongside ambiguous observations and substitutions. The
   candidate collector coalesces siblings at the same position.
3. Omit the singleton from this child's group boundaries only. Fill
   candidate references from the complete coverage mask. The existing
   [message product](../../packages/treetime/src/partition/marginal/sparse/message.rs)
   skips the unknown factor, normalizes once and folds as usual. If another
   child supplies a longer missing interval, its group counts still exclude
   the candidate.
4. Keep the actual tip edge uncovered at this position. It contributes
   no branch-length evidence. Retain insertion origins, equilibrium priors,
   inherited reconstruction and original unimputed tip calls.

## Scope and follow-up

The [benchmark](../reports/2026-12-24-sparse-insertion-model-benchmark.md)
counts singleton groups. Some arise from intersections of longer ranges
or from removing explicit sites. Those groups remain eligible for sharing.
The observed singleton percentages therefore do not predict the savings
from this change. No threshold, new profile type or post-fold cleanup is
needed. Regraft scoring and the cache policy are separate work.

Check isolated N, multiple siblings with N at the same site, overlap with
an ambiguous sibling or longer missing run, wholly unknown columns, and
a one-site insertion. Compare expanded likelihoods and edge multiplicities
against dense on small trees. Measure candidate and group counts, wall
time and peak RSS on the three sparse reference trees before claiming a
speedup. Track regraft ranking separately in the
[singleton issue](../issues/M-sparse-single-missing-sites-get-a-partial-group-instead-of-an-explicit-site.md).
