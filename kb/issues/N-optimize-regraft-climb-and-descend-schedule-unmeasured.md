# A climb-and-descend regraft schedule has not been measured

The likelihood walk searches outward from the prune site through `fn descend()` and `fn ascend()` in [packages/treetime/src/partition/marginal/sparse/walk.rs](../../packages/treetime/src/partition/marginal/sparse/walk.rs). Its radius and score-drop rules can stop a path before it reaches a target.

[kb/proposals/regraft-search-schedule.md](../proposals/regraft-search-schedule.md#b-climb-then-descend-with-the-budget-on-the-enclosed-subtree) proposes climbing to an ancestor and searching down from there. The proposed climb encloses at least `K` candidate edges, instead of taking a fixed number of steps. This could search farther along a ladder while bounding the enclosed candidate set in a balanced region.

> [!IMPORTANT]
> **Decision required.** Keep the outward walk or compare it with the proposed climb-and-descend schedule. For the latter, choose whether `K` counts edges or tips, its default, and how it combines with the distance budget in [N-optimize-regraft-distance-budget-undecided.md](N-optimize-regraft-distance-budget-undecided.md). These choices change the candidate set.

> [!IMPORTANT]
> **Investigation required.** The proposal's cost bound and expected gain have no implementation measurement. Count the candidates enclosed and visited, including polytomies and the final ancestor step. Measure the full search, including candidate generation and arm optimisation.

## Validation

Compare candidate sets and final fitted trees against the outward walk on ladder, balanced and polytomous trees. Measure time and likelihood on several dataset sizes and divergence levels. Keep the selective-round rule fixed while comparing traversal schedules.
