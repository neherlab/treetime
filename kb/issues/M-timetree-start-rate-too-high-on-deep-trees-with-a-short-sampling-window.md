# The timetree start rate is too high on deep trees with a short sampling window

With an estimated clock rate, the initial fit and pre-loop refits other than `least-squares` reroots (`packages/treetime/src/timetree/pipeline.rs#L439`, `packages/treetime/src/timetree/pre_loop.rs#L283-L289`) start from the rate of the Gaussian timetree when the slope of the root-to-tip regression is at most the divergence floor $0.1\,\bar d/(t_\text{max} - t_\text{min})$ ([kb/decisions/timetree-start-rate-falls-back-below-a-divergence-floor.md](../decisions/timetree-start-rate-falls-back-below-a-divergence-floor.md)). Since $\bar d/(t_\text{max} - t_\text{min}) \approx \mu \cdot \text{depth}/\text{span}$, the floor lies above the true rate when the root is more than about ten sampling spans deep, and then triggers even for an accurate slope. The Gaussian substitution rate that it falls back to is biased high on such trees: its conversion $\mu = \eta D/[L(D+M+N)]$ with $D$ substitutions, $M$ internal branches, $N$ tip branches and sequence length $L$ (`packages/treetime/src/clock/gaussian.rs#L154-L155`) assumes one hazard for the branching and sampling events of all branches, while a dense recent sample has a much higher sampling hazard on terminal branches than the deep internal branches have (Section 15.4 of the maintainers' derivation of the Gaussian timetree).

## Evidence

- Keeping only the last 0.3 years of samples of 20 trees of `data_n30` (120 tips, root 18 to 100 sampling spans deep): the floor lay at 1.8 to 10 times the true rate and fired on every set, although the regression slope was $-0.7$ to $2.6$ times the true rate. The Gaussian rate was 1.4 to 2.6 times the true rate. Without a coalescent prior the final rates were unchanged; with `--coalescent opt` the median $\lvert\ln\rvert$ final rate error rose from 0.115 to 0.285, with no failures
- On the trees of the validation suite the floor is 0.2 (median) to 0.86 of the true rate, so it fires there only on weak signal

## Fix direction

> [!IMPORTANT]
> **Investigation required.** Compare the single hazard with a two-class hazard on the shortened samples. A two-class hazard in the conversion $\mu = \eta D/[L(D+M+N)]$, one for terminal and one for internal branches, is the remedy that the derivation documents. It is not implemented.

## Validation

On the shortened `data_n30` sets, the start rate lies within the spread of the regression slope around the true rate, and the median $\lvert\ln\rvert$ final rate error with `--coalescent opt` is not above that without the floor (0.115).

## Before the divergence floor

On `9b10ffd3d`, `keep-opt-est` on the messy `const/rep03` set at $L=10^3$, $\mu=3\cdot10^{-3}$ started at the positive regression slope $2.29\cdot10^{-5}$. Even a tenfold step cap did not recover the true rate ([kb/reports/timetree-rate-step-coordinate-and-guards.md](../reports/timetree-rate-step-coordinate-and-guards.md#far-off-start)). The divergence floor selects the Gaussian start in this case.

### v0

`ClockTree.get_clock_model()` uses the regression slope as it is and fails only on a non-finite slope ([packages/legacy/treetime/treetime/clock_tree.py#L295-L311](../../packages/legacy/treetime/treetime/clock_tree.py#L295-L311)); it has no fallback for a non-positive slope. The Gaussian fallback of v1 is new.
