# Check that each outside profile group refines one subtree group

[compute_msg_to_child](../../packages/treetime/src/partition/marginal/sparse/forward.rs) splits the parent posterior and child message together with `group_specs`, excluding the child's no-data ranges. [visit_fixed_pairs](../../packages/treetime/src/partition/marginal/sparse/edge_profiles.rs) can therefore use the start of an outside group's first range to select the subtree profile for the whole group. It uses checked subtraction for listed sites. The [original concern](../reports/2026-12-13-sparse-partial-groups-missing-data.md) concerned independently constructed groups and saturating subtraction.

> [!IMPORTANT]
> **Investigation required.** No current counterexample is known. The [wide polytomy test](../../packages/treetime/src/partition/marginal/sparse/__tests__/test_group_profiles.rs) checks total likelihood with overlapping missing runs. Check the refinement and counts directly on an internal edge with multiple disjoint runs per group.

For every outside group, compare the subtree group at each covered position with the one at the first position, including the default group. Expand both messages per site in a small test and compare the multiplicity of every profile pair with `visit_edge_profiles`. Counts must sum to the edge's informative length. Include listed sites, a Fitch substitution, and a child group folded into the default posterior. Compare the resulting branch objective at several lengths with dense evaluation.
