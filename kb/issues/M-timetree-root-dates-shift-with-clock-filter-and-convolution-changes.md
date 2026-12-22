# Changes to the clock filter and convolution move root dates by years

## Problem

With identical commands and inputs, five Nextstrain builds move by more than one year between `b92574e3e` and `0e522d97e`. The clock filter can change which tips contribute to the posterior. Convolution changes can affect dates with a fixed rate and can also change which clades merge. The comparisons below separate these effects from differences between engines ([H-timetree-deep-node-dates-differ-from-v0-by-decades.md](H-timetree-deep-node-dates-differ-from-v0-by-decades.md)).

## Evidence

Root dates of the comparison of TreeTime v0 and v1 in the Nextstrain workflows (pipelandia). Round 1 ran an earlier v1 commit, round 2 `b92574e3e`, round 3 `0e522d97e`; v0 is the same frozen result in all rounds.

| Run                   | Build         | v1, round 1 | v1, round 2 | v1, round 3 |     v0 | Cause                                                                                                                                                                                                                                                                  |
| --------------------- | ------------- | ----------: | ----------: | ----------: | -----: | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| norovirus, published  | GII.17/genome |      1913.3 |      1851.8 |      1900.1 | 1908.3 | traced: a v1 binary of `3e9eb55be` gives 1851.84, a binary of `8364583af` (exact convolution samples at hard ends) gives 1900.09, on the same root split of 294 and 22 tips; the defect of empty time distributions moved the root in round 2 without stopping the run |
| rubella, published    | E1            |             |      1896.9 |      1902.9 | 1919.9 | `8d7e896bd`: the 33-tip clade joins the 1,674-tip clade instead of the 1,316-tip clade                                                                                                                                                                                 |
| yellow-fever, example | genome        |      1506.4 |      1507.9 |      1519.3 | 1560.2 | `0990e2b04`: the clock filter removes one more tip                                                                                                                                                                                                                     |
| dengue, published     | all/genome    |      1317.8 |      1289.2 |      1296.7 | 1315.4 | `8d7e896bd`: the root moves at a fixed clock rate                                                                                                                                                                                                                      |
| measles, published    | genome/global |      1891.6 |      1875.5 |      1873.8 | 1787.4 | `8d7e896bd`: the rate is estimated                                                                                                                                                                                                                                     |

The median internal-node date difference against v0 stays at 0.13 to 0.14 years over the three rounds, so the movement concentrates at the deep nodes. The polytomy resolution can change the topology near the root after a round-off change of node times ([M-timetree-polytomy-resolution-flips-on-round-off-of-node-times.md](M-timetree-polytomy-resolution-flips-on-round-off-of-node-times.md)), and the slope of the straight lines at soft ends carries FFT round-off ([M-distribution-convolution-soft-end-line-slope-carries-fft-round-off.md](M-distribution-convolution-soft-end-line-slope-carries-fft-round-off.md)); neither is shown to cause these moves.

## Comparisons of adjacent commits

- **Yellow fever**: from `b92574e3e` to `0990e2b04`, linear interpolation of the quartiles moves the standardized residual of `MW158340` from 3.22 to 4.08 interquartile distances. At a cutoff of 4 the tip leaves the tree. The root moves from 1507.9023 to 1519.3134. With a cutoff of 3.2 the parent commit gives 1519.3134. With a cutoff of 4.2 the later build `3e9eb55be` gives 1507.9023
- **Hard ends**: from `e7cf4f0f6` to `8d7e896bd`, the convolution computes samples across the full support at hard ends. The root dates move from 1289.1838 to 1296.7057 for dengue, from 1875.5428 to 1873.8360 for measles and from 1896.9241 to 1902.9247 for rubella. The two sides of the rubella root change from 1,349 and 1,674 tips to 1,316 and 1,707

> [!IMPORTANT]
> **Investigation required.** The comparisons identify the commits. Trace which changed convolution samples move the dengue, measles and rubella posteriors and the rubella merger. For measles, separate the change in clock rate from the effects of resolution by comparing both revisions with the rate fixed. A date change alone does not establish which estimate is more accurate.

## Reproduction

Each build runs from the data package of the pipelandia comparison with `just treetime1_external=path:<binary> check <pipeline> --profile production` in the pipelandia repository; the command line of each `refine` step is in its check log.
