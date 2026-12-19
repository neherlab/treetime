# A regraft radius of 2 and an iteration cap of 10 leave a better tree unfound

The settings used for the regraft workflow throughout [kb/reports/2026-12-15-tree-builders-benchmark.md](https://github.com/neherlab/treetime/blob/3cba229e235a8c214ee9e22313b95f88b822dc02/kb/reports/2026-12-15-tree-builders-benchmark.md) and [kb/reports/2026-12-19-large-scale-tree-building-benchmark.md](../reports/2026-12-19-large-scale-tree-building-benchmark.md) — `--regraft-radius 2` with the default `--max-iter 10` — stop the search well short of what it finds when both are relaxed, at a modest cost in time.

On `ncov/5000`, seed 1, `--regraft-slack 1`, trees scored with `optimize --max-iter 1 --no-indels`:

| radius | `--max-iter` | log-likelihood | parsimony | wall |
|---|---|---|---|---|
| 2 | 10 | −210,161.3 | 16,752 | 129 s |
| 8 | 10 | −210,027.9 | 16,742 | 148 s |
| 8 | 30 | −209,973.6 | 16,741 | 312 s |
| 16 | 30 | −209,961.0 | 16,741 | 377 s |
| CMAPLE | | −209,987.9 | 16,752 | 15 s |

Radius 2 to 8 gains 133 log units for 15% more time; raising the cap gains another 54. At radius 8 with 30 iterations the tree is 14 log units better than CMAPLE's and more parsimonious; at the shipped settings it is 174 worse. The gap to CMAPLE reported in the December 19 benchmark is therefore a configuration artefact rather than a limit of the search.

## Why the radius is nearly free to widen

The parsimony candidate filter absorbs the wider neighbourhood: places scored rise only 12% from radius 2 to radius 8 (1.72 M to 1.93 M), because `--regraft-slack 1` already restricts scoring to the branches parsimony supports. The radius throttles the search without saving much work.

The gain saturates by radius 8 on this dataset: radius 16 adds 4.7 log units for 15% more time.

## On mpox the same settings bind, but the economics are much worse

`mpox/clade-ii/2000`, same protocol:

| radius | `--max-iter` | log-likelihood | parsimony | wall | rounds |
|---|---|---|---|---|---|
| 2 | 10 | −338,160 | 7,060 | 582 s | 10 (limit) |
| 8 | 10 | −338,122.2 | 7,057 | 1,013 s | 10 (limit) |
| 8 | 30 | **−338,103.2** | 7,056 | 1,513 s | 22 |
| 16 | 30 | −338,105.0 | 7,057 | 1,699 s | 24 |
| CMAPLE | | −338,287 | 7,079 | 96 s | |

The direction is the same — both settings bind, the loop converges at 22 rounds when allowed, and radius saturates by 8 — but the return is far smaller: radius 2 to 8 gains 38 log units for 74% more time, against 133 for 15% on SARS-CoV-2, and the extra iterations add 19 rather than 54. The longer genome makes each scored place more expensive while the filter admits relatively more of them. A single default will therefore not be right for both; the saturation point is cheap on SARS-CoV-2 and dear on mpox.

Note that we already beat CMAPLE on mpox at this size at the shipped settings, by 127 log units, and by 184 at radius 8 with 30 iterations. CMAPLE's mpox advantage in the benchmark begins at 5,000 sequences, where the corrected settings could not be measured: the arm takes 50 minutes at radius 2 with 10 iterations, so radius 8 with 30 would exceed the benchmark's one-hour limit. **Whether the correction also overturns the mpox result at 5,000 and above is unresolved.**

## The loop converges when the cap allows it

Every `--max-iter 30` arm stopped on its own, at 22 to 24 rounds. The observation in the December 19 benchmark that the regraft phase "stopped at the iteration limit with rounds still moving subtrees" describes the cap, not a search that fails to converge. The same holds at `--max-iter 10` for radius 2, which also ends at the limit.

## The beam (`drop`) is inert and is not the knob

`RegraftSettings::drop`, the stopping rule that ends the walk where the score has fallen that far below the best place found, is 10.0 by default against CMAPLE's `14*log(L)` = 144 for SARS-CoV-2. It makes no difference: at radius 8 widening it to 150 gains 5.6 log units for 15% more time, and on `ncov/500` radius 2 and radius 8 give identical likelihoods at `drop` 10 and 150. The walk exhausts the radius long before the beam binds. `--regraft-drop` was added to measure this.

## Fix direction

- Decide defaults for `--regraft-radius` (unset today; the struct default of 4 is never used because the CLI always supplies the flag) and for the regraft phase's iteration cap, which currently shares `--max-iter` with the rest of the loop. The two datasets want different values, so consider scaling the radius by genome length or by the cost of a scored place rather than fixing it.
- Settle the mpox question at 5,000 sequences and above, which needs more than an hour per arm.
- Consider separating the regraft phase's cap from `--max-iter`, so that raising the number of regraft rounds does not also change the branch-length phase.
- The rounds now walk only the subtrees near the last moves, so the same `ncov/5000` tree costs 216 s rather than 312 s ([kb/reports/2026-12-19-regraft-staleness.md](../reports/2026-12-19-regraft-staleness.md)); the time that frees is best spent on the rounds this issue asks for.
- The remaining deficit against CMAPLE after this is speed, not quality: 216 s against 15 s. That is the subject of [kb/proposals/regraft-search-schedule.md](../proposals/regraft-search-schedule.md).

## Impact

Every run of the flagship workflow to date, including the two benchmark reports, used settings that give up 130 to 190 log units on SARS-CoV-2 at 5,000 sequences for a saving of about 15% in time. The reports' conclusion that CMAPLE builds the better tree does not survive the correction at this size.
