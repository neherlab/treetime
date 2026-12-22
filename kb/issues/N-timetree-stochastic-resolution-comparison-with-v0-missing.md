# The stochastic polytomy comparison with v0 lacks recorded results

[kb/decisions/timetree-stochastic-polytomy-resolution.md](../decisions/timetree-stochastic-polytomy-resolution.md) specifies event and topology checks. They do not show how the distribution of resolved trees differs from v0 across complete runs.

> [!IMPORTANT]
> **Investigation required.** Locate or repeat the comparison of v1 with v0 `--stochastic-resolve` over independent runs on `data/ebola/20` and `data/sc2/5100`. Record the input trees, model settings, code revisions and seeds. Compare the distribution of child counts per starting polytomy, tree shape and final likelihood. Check that likelihood definitions agree before comparing their values.

Use the [v0 generator](../../packages/legacy/treetime/treetime/treetime.py#L872) and the [v1 sweep](../../packages/treetime/src/timetree/optimization/polytomy/sweep.rs). The event rules differ, so matching individual draws is not a valid check. Distinguish the effect of the merger-rate schedule from the effects of the three v0 defects listed in the decision.
