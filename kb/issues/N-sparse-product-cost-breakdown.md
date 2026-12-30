# Attribute sparse product cost to elementary operations

[Earlier profiles](../reports/2026-12-30-spr-review-fixes.md#where-the-time-goes-now) combine marginal passes and SPR products. The exclusive cost of computing, counting and storing rows under the current fold remains unknown.

> [!IMPORTANT]
> **Investigation required.** Start with the [baseline and counters](../proposals/sparse-likelihood-primitives.md) on fixed SC2 and mpox trees. Separate setup and search, then distinguish ordinary products, full log products, divisions, terminal scores and row collection by operand count. Report work units, allocation traffic and exclusive timing separately. Check instrumentation overhead against an uninstrumented run.

Capture representative inputs for replay, including upper-tail cases. Publish one dated report with revision, settings, repeated timings, candidate counts and gains. Use it to rank arithmetic, interval counting, state access and fitting changes. Keep the local fixed-arm experiment separate from the baseline.

Include the [interval-length regression](../proposals/sparse-likelihood-primitives.md#ranges-must-stay-sparse) and count transient single-site calls in fallback paths, even when the returned representation is compact.

## First measurements

The [four-tree breakdown](../reports/2026-12-30-sparse-primitive-costs.md) separates the walk, fitting, backward and forward passes by caller and operand count. Use the two-operand division and wide mpox products as the first replay inputs. Compare range counting and the boundary sweep independently of profile arithmetic. Keep the fixed-arm experiment separate. Allocator byte counts and isolated replay comparisons remain open.
