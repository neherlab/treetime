# Isolate the effect of a minimum candidate count in likelihood SPR

The [adaptive discovery experiment](../reports/2027-01-02-adaptive-likelihood-spr-discovery.md) found a gain on Lassa with pendant scoring and a floor of four candidates. Lassa lacked the count-only floor control. The large-tree regressions also combined both changes.

> [!IMPORTANT]
> **Investigation required.** Before reconsidering the filter, compare count and pendant scoring with and without the floor at radius 10 on identical starts. Include Lassa, dengue and a large-tree control. Compare final likelihood at matched time and time at matched quality. Run each policy in a fresh process and compare the default with the pre-experiment build at `82ac392be`.

For snapshot comparisons include all fitted targets in the reference, report truncated searches and policy wins above reference, and weight strata by final sample counts. Check missing-site handling and partition rounding before reusing the split proxy. Record whether the floor alone explains the gain and at what cost.
