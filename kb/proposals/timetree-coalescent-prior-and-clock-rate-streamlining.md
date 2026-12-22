# Proposal: one coherent coalescent prior and clock-rate update in the timetree loop

The [initialization](../../packages/treetime/src/timetree/init.rs) can seed the prior from Gaussian node times. The [refinement loop](../../packages/treetime/src/timetree/refinement_loop.rs) computes current expectations for the fit but replaces the stored expectation for the prior when topology changes. The [rate step](../../packages/treetime/src/timetree/optimization/marginal_clock_rate.rs) narrows its probe window after interior maxima.

## Open questions

- Compare the variance offset for node widths and anchoring root survival at the regression root rather than the Gaussian root
- Compare keeping the prior expectation on an unchanged topology with rebuilding it every round. Check how the expected lineage count affects polytomy merger rates
- Compare the shrinking probe window with a curvature-scaled window and check rate uncertainty at low signal. Would an external log-normal rate prior help? A prior on the rate also needs a starting rule when regression gives a non-positive rate. See [kb/issues/M-timetree-rate-step-window-and-rate-uncertainty.md](../issues/M-timetree-rate-step-window-and-rate-uncertainty.md)

> [!IMPORTANT]
> **Investigation required.** Repeat the comparisons below with the current rate step. The earlier validation used 240 sets. Here L is sequence length and μ is the clock rate.

**Evidence** (240 validation sets, true topology and root; scripts outside the repository, `gaussian_timetree.py` and
`rtt_ols.py` with `tension=True`):

| internal nodes without the root: RMSE (bias), years | Gaussian at the OLS rate | clade regression at the OLS rate | time passes without prior, true rate |
| --- | --- | --- | --- |
| $L=10^4$, $\mu=10^{-2}$ | 0.063 (0.00) | 0.112 | 0.033 (-0.01) |
| $L=10^4$, $\mu=3\cdot10^{-4}$ | 0.28 (-0.04) | 0.58 | 0.31 (-0.22) |
| $L=10^3$, $\mu=10^{-3}$ | 0.39 (-0.01) | 0.81 | 0.97 (-0.72) |
| $L=10^3$, $\mu=3\cdot10^{-4}$ | 0.47 (+0.04) | 1.21 | 3.65 (-2.68) |
| lineage curve $\int\lvert\bar k - k\rvert\,dt$, lineage-years, $L=10^3$, $\mu=3\cdot10^{-4}$ | 65 | 103 | 1043 |

- The Gaussian root was too young at every rate tried (mean bias $+0.6$ to $+7.6$ years at the OLS rate), where the
  regression root showed no comparable bias.
- At the true rate the Gaussian $\pm1.645\sigma$ covers 90% of the true times; at the OLS rate 73-87%, hence the
  rate term in the widths.

## Rate calibration

Comparison, 240 validation sets, `--coalescent opt`, estimated rate, `--keep-root`, reported 90% interval with and without `--confidence`: coverage 0.887 against 0.885 overall, 0.866 against 0.854 for nodes older than 10 years; widths grow by under 1% because most nodes lie within months of their tips. Rate calibration, $z = (\hat\mu - \mu)/\sigma_\mu$:

| set | mean $z$ | sd $z$ | $\lvert z\rvert < 1.645$ | median $\sigma_\mu/\hat\mu$ | median $\lvert\hat\mu/\mu - 1\rvert$ |
| --- | --- | --- | --- | --- | --- |
| $L=10^4$, $\mu=10^{-2}$ | -0.50 | 1.11 | 0.83 | 0.010 | 0.010 |
| $L=10^4$, $\mu=10^{-3}$ | -0.19 | 1.48 | 0.77 | 0.024 | 0.022 |
| $L=10^4$, $\mu=3\cdot10^{-4}$ | -2.01 | 2.01 | 0.37 | 0.031 | 0.060 |
| $L=10^3$, $\mu=10^{-2}$ | -0.31 | 2.14 | 0.47 | 0.024 | 0.044 |
| $L=10^3$, $\mu=10^{-3}$ | -7.06 | 7.33 | 0.21 | 0.037 | 0.204 |
| $L=10^3$, $\mu=3\cdot10^{-4}$ | -21.4 | 16.3 | 0.00 | 0.044 | 0.420 |

## Effect of the initial prior


Comparison, 240 validation sets, `--coalescent opt`, estimated rate, `--keep-root`, against the prior-free seed:

| | prior-free seed, 2 rounds | initialization, 2 rounds |
| --- | --- | --- |
| 90% coverage | 0.885 | 0.889 |
| node RMSE, years | 0.213 | 0.216 |
| total run time | 2145 s | 1843 s |
| median $\lvert\ln\rvert$ rate error, $L=10^3$, $\mu=10^{-3}$ / $3\cdot10^{-4}$ | 0.229 / 0.545 | 0.144 / 0.505 |
| nodes older than 10 years: coverage / bias | 0.854 / +0.06 | 0.794 / +0.77 |

At high signal the two agree. At $L=10^3$, $\mu=3\cdot10^{-4}$ the root turns from 2.3 years too old to 3.3 years too young: the frozen expectation keeps the young bias of the Gaussian root, as it kept the old bias of the prior-free pass. `data/dengue/500` completes (10 s); `data/ebola/{20,100,362}` stay stable, rates within 1-2% of before.

An init without a time pass, with the loop rebuilding the expectation after its first round, was rejected: with the expectation rebuilt once it loses one settling pass and the low-signal rate collapses (RMSE 3.8 years at $L=10^3$, $\mu=3\cdot10^{-4}$); blending the clock lengths from the Gaussian times or rebuilding before the first rate step does not change that. Rebuilding every round recovers it and, at three rounds, calibrates best of all variants (coverage 0.900, 0.846 for nodes older than 10 years, about the run time of the initialization), but has the worst low-signal rate (0.99). Every variant's low-signal rate degrades from two to three rounds, so compare both schedules again.
