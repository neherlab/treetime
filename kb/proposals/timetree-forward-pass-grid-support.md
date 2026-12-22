# Alternatives for large timetree grids

[kb/decisions/timetree-forward-posterior-trimming.md](../decisions/timetree-forward-posterior-trimming.md) covers posterior trimming and the forward spacing cap. Large grids remain possible during refinement ([kb/issues/N-timetree-forward-fine-fallback-can-build-large-grids.md](../issues/N-timetree-forward-fine-fallback-can-build-large-grids.md)).

> [!IMPORTANT]
> **Investigation required.** The measurements below describe experiments with earlier grids. Check the cost and accuracy on the current implementation before adopting an alternative.

## Branch distributions

With the forward pass fixed, building the branch distributions is half the run time of the simulated set (0.9 s of 1.9 s per round). Of that, 93% is evaluating the per-site likelihood at the 300 grid branch lengths (`fn evaluate_log_lh_on_grid()`), 5-6% building the edge contributions, about 1% re-windowing. It scales with the mutations: 0.81 s per round at $\mu=10^{-2}$, 0.11 s at $\mu=10^{-3}$ ($L=10^4$, 400 tips). Directions: fewer evaluation points with interpolation of the smooth log-likelihood, or grouping sites with the same pattern.

## Operand tails

Prototype: before each convolution, `Linear` tails of both operands are resampled onto the grid for 12 nats of decay at the operand's spacing (`HardApproach` tails, the branch distributions' side near zero length, left as they are). Calibration comparison, without trimming: at $L=10^3$, $\mu=3\cdot10^{-4}$ coverage 0.830 to 0.817 and date RMSE 0.494 to 0.586; at a fixed true rate on one set the interval widths stay within 1% (median 0.994) and dates within 0.14 years, while with an estimated rate the probes of the rate step change (one set: rate $1.9\cdot10^{-4}$ to $2.3\cdot10^{-4}$, true $3\cdot10^{-4}$). The prototype also fails on 31 of 240 runs, all with $\mu \ge 10^{-3}$, $L=10^4$ or $\mu=10^{-2}$ (`NaN` when re-peaking a backward message), so its high-signal numbers are biased. No sign that the dropped tails limit the low-signal coverage; the coarse-grid effect above is the larger one. Not pursued.

## Node regrid at mass quantiles does not meet a 1% accuracy rule

- **Construction**: after the messages of a node are combined, in the backward and in the forward pass, the node distribution is resampled to $n$ points over a window. A hard side stays at its grid edge. A soft side ends at the nearer of the $\epsilon$ mass quantile and the point where the density falls to $10^{-15}$ of the peak. When the resampled grid changes the window mass by more than 1%, the node keeps its input grid
- **Study**: $\epsilon \in \{10^{-3}, 10^{-4}, 10^{-6}, 10^{-9}\}$ times $n \in \{100, 200, 300, 600, 1200\}$ on `flu/h3n2/20`, `flu/h3n2/200`, `ebola/362`, `zika/86`, `rsv/a/500`, `mpox/clade-ii/500`, `dengue/500` and `lassa/L/200`, against the same pipeline without the regrid. The accuracy rule: every node date and both 90% bounds stay within 1% of the reference 90% width
- **Result**: no setting meets the rule. The best setting, $\epsilon = 10^{-9}$ with 100 points, moves one node by 0.213 of its 90% width (`mpox/clade-ii/500`, `OL504743`); $\epsilon = 10^{-6}$ with 200 points reaches 0.532, $\epsilon = 10^{-3}$ with 300 points 3.2 (`dengue/500`). Errors do not fall as $n$ grows to 1200
- **Cause**: the window spans many 90% widths, so $n$ points leave few points inside the 90% interval, and a node date is a grid peak, so its error is of the order of the window spacing. With 5000 to 20 000 points the deviation falls to about 1% on `zika/86`, `ebola/362` and `flu/h3n2/200`
- **Fallback**: 13% to 44% of the regrid calls keep their input, fewer as $n$ grows (0% at 20 000 points)
- **Grid size**: the regrid does not bound it. The largest grid of every setting, 440 000 to 984 000 points, is a convolution grid, of the order of the reference (793 186 points on `lassa/L/200`), and some settings exceed the grid point limit of 1 000 000 where the reference does not
- **Conclusion**: a fixed point count over a mass window costs accuracy and leaves the largest grids, the convolution grids, unchanged. This proposal trims only the forward posterior and caps the spacing of the convolution output instead
- **Provenance**: local branch `worktree/feat/timetree-node-regrid-parameters`, commits `e085de2e1` and `adbbf3f65`

## Cost of the v0 convolution grid rule

v0 convolves at the spacing $\Delta t = \max(0.005\,m,\ \min(w_a, w_b) / 150)$ [packages/legacy/treetime/treetime/node_interpolator.py#L162](../../packages/legacy/treetime/treetime/node_interpolator.py#L162), where $m$ is the branch length of one mutation and $w_a$, $w_b$ are the full widths at half maximum of the two operands, and samples the branch from the lower end and the node from the lower or upper end of its effective support (density above $10^{-15}$ of the peak) over twice the larger support width [packages/legacy/treetime/treetime/node_interpolator.py#L199-L209](../../packages/legacy/treetime/treetime/node_interpolator.py#L199-L209).

A separate regridding experiment measured release builds with `-j 1`:

- **The v0 spacing rule** (`00a2d21da`): `ebola/362` 1.1 s to 2.1 s
- **The hard side of a cropped FFT result stored at the FFT spacing out to the operand ends** (`13fa8ddb0`): `flu/h3n2/200` 1.45 s to 3.6 s, with 3 to 6 times the memory on cases of the validation suite
- **Soft operand tails sampled past the effective support by the larger support width** (`38a325f2b`): `ebola/362` 3.2 s to 5.9 s
- **The whole stack**: 5.9 s (`ebola/362`), 10.2 s (`flu/h3n2/200`), 175 s and 2.15 GB (`sc2/5100`), against 1.0 s, 1.3 s, 33 s and 1.0 GB on `rust` of 2026-10-19. 7 of 36 runs of a validation subset failed, 6 of them on the grid point limit; on the bisected cases all failures appear with the node regrid, and without it one failure remains (a backward message gridded over \[1080.26, 2024.7\] at spacing $4.7 \cdot 10^{-4}$, 2.0 million points)

The stored extension is expensive because its length is the distance from the crop point to the physical hard end of the result, the sum of the operands' hard ends. In the forward pass that end is inherited from the root, so the extension spans the whole inherited support at the FFT spacing. v0 represents the same extension with 9 points between the crop point and its bound, whatever the distance [packages/legacy/treetime/treetime/node_interpolator.py#L251-L254](../../packages/legacy/treetime/treetime/node_interpolator.py#L251-L254). A representation of constant size avoids this cost.

## A hard edge at an FFT crop point removes density that another message needs

- **Construction**: the FFT result is cropped where it falls below $10^{-13}$ of its peak, as in v0 [packages/legacy/treetime/treetime/node_interpolator.py#L226](../../packages/legacy/treetime/treetime/node_interpolator.py#L226), and the side of the result opposite its soft tail is set `Hard` at the crop point
- **Effect**: on `lassa/L/50` with `--max-iter=0`, the posterior of `NODE_0000005` peaked on its own cut edge, 1908.69 with the 90% interval \[1906.05, 1908.69\]. With the result extended by the 3-cell slope to its physical hard end, the node is dated 1853.64 \[1828.23, 1875.55\]; before the stack changed the FFT convolution (commit `58a00ff0c`) it was dated 1850.16 \[1825.48, 1871.83\]
- **v0**: v0 extends cropped ends when the slope points down toward the bound, using up to three cells out to its bounds `Tmin` and `Tmax` [packages/legacy/treetime/treetime/node_interpolator.py#L241-L256](../../packages/legacy/treetime/treetime/node_interpolator.py#L241-L256)
- **Conclusion**: cutting a message where its own density is small removes density where the product with another message has its mass. This is the hazard behind the rule above that convolution outputs and backward messages are not trimmed
- **Provenance**: commit `13fa8ddb0` of the stack

## Moment matching

For a branch with standard deviation σ no larger than the other grid spacing dx, a shift by the mean and a three-point kernel with weights [s/2, 1-s, s/2], where s = (σ/dx)², preserve mass, mean and variance. Only 0 to 6% of convolutions qualified in the experiment.

## A point shortcut for a narrow branch picks the wrong mode of a two-mode node

- **Construction**: when the effective support of the branch distribution is narrower than the full width at half maximum of the node distribution divided by 150, the stack shifts the node distribution by the branch peak instead of convolving
- **Case**: a node distribution with modes at 0 and 100, standard deviations 0.001 and 0.1, heights 1 and 0.99, and a Gaussian branch distribution with standard deviation 0.02. The width at half maximum of the node is that of its wide mode, so the shortcut applies. The full convolution lowers the narrow mode to 0.04994 and the wide mode to 0.97077, so the mode moves to 100; the point shortcut keeps both heights and the mode at 0
- **Conclusion**: a gate on the global width of the node has no error bound, because a node feature narrower than the branch passes it. At a node feature with standard deviation $\sigma_f$, the shortcut errs by about $\sigma_b^2 / (2\sigma_f^2)$ in neg-log when $\sigma_b \ll \sigma_f$, where $\sigma_b$ is the standard deviation of the branch distribution, and by more as $\sigma_b$ approaches $\sigma_f$. The [moment matching](#moment-matching) of this proposal gates on the other operand's grid spacing instead: a grid that resolves a feature narrower than the branch has a spacing below $\sigma_b$, so the branch is convolved in full

## Issues

- [M-distribution-convolution-drops-operand-tails.md](../issues/M-distribution-convolution-drops-operand-tails.md): operand tails in the convolution
- [N-timetree-branch-grid-evaluated-one-length-at-a-time.md](../issues/N-timetree-branch-grid-evaluated-one-length-at-a-time.md): branch evaluation cost

## Related

- [M-timetree-node-dates-move-when-a-time-grid-gains-one-point.md](../issues/M-timetree-node-dates-move-when-a-time-grid-gains-one-point.md): node dates at the grid argmax move when a grid changes by one point
- [M-timetree-near-flat-soft-tail-stretches-the-time-grid.md](../issues/M-timetree-near-flat-soft-tail-stretches-the-time-grid.md): a soft tail with a slope near zero puts a mass quantile far outside the grid
- [M-timetree-narrow-branch-distribution-forces-millions-of-grid-points.md](../issues/M-timetree-narrow-branch-distribution-forces-millions-of-grid-points.md): a narrow branch distribution passes its spacing to the forward product, which then needs millions of points
