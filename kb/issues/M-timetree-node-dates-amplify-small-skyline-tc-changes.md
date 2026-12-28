# Node dates amplify a small change of the skyline Tc by orders of magnitude

On `data/ebola/362` with the skyline coalescent, a change of at most 3.1e-8 (relative) in the $T_c$ values of the first skyline fit moves the final $T_c$ values by up to 6.5e-5 (relative) and the node dates by up to 0.002 years. That is about 2000 times the input difference in $T_c$. The input difference is below the project threshold of 1e-6 for numerical differences, and the output differences are above it. A step of the time inference that reacts this strongly to its $T_c$ input can also move results under other small changes.

## Evidence

Measured on Mon 28 Dec 2026 with the smoke case `timetree/ebola/362/skyline` of `dev/smoke.toml` (`timetree --tree=data/ebola/362/tree.nwk --metadata=data/ebola/362/metadata.tsv --alignment=data/ebola/362/aln.fasta.xz --include-leaves --seed=42 --coalescent=skyline`, release build). The stop rule of the skyline solve (`fn solve_log_tc()` in `packages/treetime/src/coalescent/skyline.rs`) changed from "largest gradient component below 1e-8" to "largest Newton step in $\ln T_c$ below 1e-8". A probe ran both rules on the same input of each skyline fit:

| Skyline fit | Stop rule | Iterations | Cost | Largest gradient component | Largest Newton step |
| --- | --- | ---: | --- | ---: | ---: |
| 1 | gradient | 100 (limit) | 742.1941059102813 | 1.559e-7 | 3.130e-8 |
| 1 | Newton step | 4 | 742.1941059102817 | 1.021e-14 | 2.094e-15 |
| 2 | both, same end point | 4 | 734.5902216038601 | 7.1e-15 | 2.1e-16 |
| 3 | both, same end point | 4 | 674.6426642864428 | 7.1e-15 | 6.5e-16 |

Fit 1 runs on the tree of the initial dating, which is the same under both rules. Its two end points differ by at most 3.1e-8 in $T_c$ (relative), and their costs are equal within rounding. So the only input difference between the two runs is this $T_c$ change. It grows as follows:

- **Round 1 of the tracelog**: `max_time_change` 0.2455852858772687 against 0.24558530652575428, `log_lh_time` -1628.5699300766387 against -1628.5717018300961 (1.8e-3 nats), `log_lh_coal` -662.5118771582245 against -662.515822307275 (3.9e-3 nats)
- **Final skyline**: $T_c$ of the segments up to 6.5e-5 (relative), for example 0.5542621274031254 against 0.5542932287193814 in the first segment; coalescent log-likelihood -665.7882 against -665.7972
- **Final dates and clock**: node dates up to 0.002 years (Auspice `num_date`), branch lengths of the time tree up to 0.19 (relative, on short branches), clock rate 0.0008991168140610381 against 0.0008991014128293476 (1.7e-5 relative)

The other timetree cases of the quick smoke tier gave the same outputs under both stop rules, so this measurement has no second dataset.

> [!IMPORTANT]
> **Investigation required.** Name the discrete step of the time inference that turns the 3.1e-8 $T_c$ difference of skyline fit 1 into the 1.8e-3 nats difference of `log_lh_time` in round 1. Suspected steps are a grid choice (a point count, a window or trim cut, a tail fit) or the argmax of `fn DistributionFunction::likely_time()`. To collect the evidence, run round 1 twice in a probe build, once with the $T_c$ values of fit 1 multiplied by $1 + 3 \cdot 10^{-8}$, record the discrete grid choices of the time inference in both runs, and name the first choice that differs.

## Related

- [M-timetree-outputs-depend-on-the-rounding-of-the-platform.md](M-timetree-outputs-depend-on-the-rounding-of-the-platform.md): last-bit differences grow through discrete grid choices of the time inference, with the same method of locating the amplifying step
- [M-timetree-node-dates-move-when-a-time-grid-gains-one-point.md](M-timetree-node-dates-move-when-a-time-grid-gains-one-point.md): node dates move when a time grid gains or loses one point
