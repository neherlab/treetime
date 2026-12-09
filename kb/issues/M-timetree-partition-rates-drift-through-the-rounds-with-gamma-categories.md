# With gamma rate categories, the partition rates drift through the timetree rounds

The model update of each `timetree` round fits the relative partition rates μ_p, the gamma shapes α and the GTR parameters again on the clock branch lengths of the round ([kb/decisions/timetree-model-update-in-each-round.md](../decisions/timetree-model-update-in-each-round.md)). With `--gamma-categories 4`, the rates of `data/flu/h3n2/500/timetree-srd06.yaml` move in the same direction in every round and have not settled after 12 rounds, while the sequence log-likelihood falls and the time log-likelihood rises. Without gamma rate categories, the rates of the same configuration stay within 4e-4 from round 1 on.

## Evidence

`treetime timetree --config data/flu/h3n2/500/timetree-srd06.yaml --max-iter 15 -v` (two partitions, `codon-12` and `codon-3`, `gamma_categories: 4`), release build of commit `d5c930c2c`. The clock rate stays at 3.308e-3 in every round, and each rate step reaches its maximum under a site-weighted mean of 1 in 3 or 4 Newton steps:

| Round | μ `codon-12` | μ `codon-3` | α `codon-12` | α `codon-3` | Sequence log-likelihood | Time log-likelihood |
| ----- | ------------ | ----------- | ------------ | ----------- | ----------------------- | ------------------- |
| 1     | 0.6477       | 1.7047      | 0.2757       | 2.2708      | -13087.93               | -992.64             |
| 2     | 0.6891       | 1.6217      | 0.2792       | 2.1317      | -13109.43               | -955.49             |
| 4     | 0.7521       | 1.4958      | 0.2744       | 2.1817      | -13134.67               | -931.11             |
| 8     | 0.8172       | 1.3656      | 0.2663       | 2.4153      | -13153.08               | -920.92             |
| 12    | 0.8465       | 1.3071      | 0.2623       | 2.5103      | -13164.35               | -912.37             |

The same configuration with `--gamma-categories 1` keeps the rates at 0.5541 and 1.8915 (±4e-4) in rounds 1 to 6, and its sequence log-likelihood rises from -13370.57 to -13361.83.

On `data/dengue/2000` with codon positions and `--gamma-categories 4` (`--config data/dengue/2000/timetree.yaml --annotation data/dengue/2000/annotation.gff3 --partitions codon-positions --branch-length-mode marginal --max-iter 10`), the clock rate stays at 7.955e-4 and the coding rates stay within 2 % of round 1, but the rate of the non-coding partition rises while it alternates between the odd and the even rounds: 1.754, 1.752, 1.806, 1.786, 1.846, 1.820, 1.881, 1.846, 1.902, 1.863 in rounds 1 to 10, about 3 standard errors of ln μ_p (0.020) over 10 rounds. The time log-likelihood falls from -5768.7 to -6002.8 in the same rounds.

The default run stops after 2 rounds, so the rates that `timetree` writes with gamma rate categories depend on `--max-iter`: 0.689 and 1.622 by default, 0.846 and 1.307 after 12 rounds.

> [!IMPORTANT]
> **Investigation required.** Find which step of the round moves the rates: trace the rates with the α step held at the α of round 1, then with W and π held at the first fit, and compare the clock branch lengths of the rounds with the ML branch lengths. Measure whether the rates converge, and to what values.

## Impact

With gamma rate categories, the written partition rates, gamma shapes and node dates depend on the number of rounds, and the sequence log-likelihood falls by 76 nats over 12 rounds on the example above.
