# Measure the remaining cost of regraft proposals

The parsimony filter ([kb/algo/sparse-regraft-walk.md](../algo/sparse-regraft-walk.md#the-parsimony-candidate-filter)) restricts likelihood scoring to promising branches when `--regraft-slack` is set. The walk still carries messages along paths to those branches. It prepares profile references once per round and retains the home placement and a bounded list of alternatives per walk. Indel repair runs after selection.

In the single-threaded synthetic comparison in [kb/reports/sparse-regraft-scoring.md](../reports/sparse-regraft-scoring.md#substitution-profiles-with-gap-and-unknown-ranges-treated-alike), proposals took 743 of 768 ms on the deep tree with shared deletions and 252 of 261 ms on the complete balanced tree. These times include preparation.

> [!IMPORTANT]
> **Investigation required.** Repeat the breakdown on deep and shallow trees at fixed radius, slack and thread count. Separate round preparation, screening, propagation, leave-one-out products, site gathering ([N-build-regraft-walk-gathers-insertion-sites-anew.md](N-build-regraft-walk-gathers-insertion-sites-anew.md)), scoring and length optimisation. Report visited edges and scored placements alongside wall time and peak memory.

Compare the ordered moves and final likelihood with the same starting tree. Use the gap and unknown versions of each fixture to detect work that scales with the encoding of missing data.
