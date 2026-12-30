# Derive profile intersections independently of stored table boundaries

[Edge pairing](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs), [missing-row restriction](../../packages/treetime/src/partition/storage/sparse.rs) and [unobserved likelihood](../../packages/treetime/src/partition/marginal/sparse/forward.rs) rely on aligned outside tables. A single table crossing a missing boundary or two child profiles invalidates the current first-position checks.

Implement the [intersection contract](../proposals/sparse-profile-simplification.md#representation-and-intersection-contract) on current layouts first. Intersect the two profiles and coverage masks, include uncovered default spans, exclude the union of listed sites and edge changes once, and count by the applicable reference key. Keep true ranges grouped. Retain existing alignment constraints until every consumer agrees.

> [!IMPORTANT]
> **Investigation required.** Compare pair multiplicities, inherited rows, missing contributions, transition counts and fitted objectives on a mixed missing and observed layout. Measure extra lookups against eliminated storage and boundary work. Cache fixed edge pairs outside the length solver. Check partition-local coordinates and changed keys across insertions and deletions.
