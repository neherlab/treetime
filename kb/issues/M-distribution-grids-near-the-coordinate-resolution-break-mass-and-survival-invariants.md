# Grids near the coordinate resolution break mass and survival invariants

Time distributions live on calendar coordinates, where the unit in the last place (ulp) of a date near 2000 is $u = 2^{-42} \approx 2.3 \cdot 10^{-13}$ years. When a grid spacing or a tail decay scale comes close to this resolution, the mass model (`struct MassProfile` in `packages/treetime-distribution/src/distribution_ops/mass_profile.rs`) and the survival functions of the coalescent prior lose two invariants. Each cell of the mass model has the width between its end coordinates as the grid stores them after rounding ([packages/treetime-distribution/src/distribution_ops/mass_profile.rs#L130-L132](../../packages/treetime-distribution/src/distribution_ops/mass_profile.rs#L130-L132)).

## Survival cutoff rounded to the grid edge

`fn function_survival()` takes the $10^{-9}$ quantiles as the ends of the survival interpolant and does not check the mass that remains beyond them after rounding ([packages/treetime/src/timetree/max_posterior_region.rs#L93-L135](../../packages/treetime/src/timetree/max_posterior_region.rs#L93-L135)); `fn NodeSurvival::at()` returns 0 at and after the last knot ([packages/treetime/src/coalescent/mean_field.rs#L600-L608](../../packages/treetime/src/coalescent/mean_field.rs#L600-L608)). For a tail whose decay scale is below the coordinate resolution, the quantile rounds to the grid edge. Case: start 2000, spacing $10^{-10}$, neg-logs $[0, 0]$, a `Hard` left side and a `Linear` right side of slope $10^{15}$:

- the stored end point lies $H = 1.000444 \cdot 10^{-10}$ after the start
- the exact survival there is $1 / (1 + 10^{15} H) = 9.995 \cdot 10^{-6}$
- the upper quantile lies $9.2 \cdot 10^{-15}$ past the end point, which rounds to the end point, and the interpolant reads 0 there

The error is about $10^{-5}$. The survival interpolant drops the mass beyond the rounded cutoff.

## Mass changes under translation

`fn Grid::shifted()` rebuilds a grid from the shifted endpoints and the point count ([packages/treetime-grid/src/grid.rs#L150-L152](../../packages/treetime-grid/src/grid.rs#L150-L152)). The confidence region centers the posterior on its peak before computing the mass ([packages/treetime/src/timetree/max_posterior_region.rs#L188-L192](../../packages/treetime/src/timetree/max_posterior_region.rs#L188-L192)). Case: start 2000, end $2000 + 3u$, three points, neg-logs $[0, \ln 4, \ln 4]$, both sides `Hard`:

| Quantity | Original | After centering |
| --- | --- | --- |
| Coordinates relative to the start, in units of $u$ | $[0, 2, 3]$ | $[0, 1.5, 3]$ |
| Densities | $[1, 0.25, 0.25]$ | $[1, 0.25, 0.25]$ |
| Total mass | $1.5\,u$ | $1.3125\,u$ |

> [!IMPORTANT]
> **Investigation required.** No input is known to produce such grids. Log the smallest grid spacing and the steepest tail slope, relative to the coordinate ulp, of every node posterior and message on the example datasets, the validation subset, and runs at fixed clock rates far above the estimated ones (for example `data/mpox/clade-ii/1000` at `--clock-rate=0.5`).

## Fix direction

One owner policy for distributions near the coordinate resolution: either represent a distribution narrower than the resolution as a point at its coordinate, with its total mass as the amplitude, or compute masses, quantiles and translation in local coordinates relative to one origin throughout. Check the mass that a rounded cutoff omits, and return an error when the coordinate resolution prevents the survival bound.

## Validation

- The survival case above stays within $10^{-8}$ through `fn NodeSurvival::of_posterior()`, on both reflected sides
- Translation of the case above keeps the total mass within rounding
