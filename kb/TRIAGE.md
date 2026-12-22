# Known issues triage

## Decisions

- **[kb/issues/M-clock-filter-has-no-z-score-method-only-the-global-iqd-fence.md](issues/M-clock-filter-has-no-z-score-method-only-the-global-iqd-fence.md)**: choose the CLI surface of a second, z-score filter (v0's `--clock-filter-method`, a separate `--clock-filter-z`, or replacing the IQD rule), how the two rules compose, whether the z's are rescaled by a robust dispersion estimate so `clock` needs no sequence length, and whether the filter iterates ([kb/proposals/clock-filter-z-score-from-the-gaussian-timetree.md](proposals/clock-filter-z-score-from-the-gaussian-timetree.md))

## Research

- **[kb/issues/N-optimize-regraft-walk-recomputes-child-products-per-walk.md](issues/N-optimize-regraft-walk-recomputes-child-products-per-walk.md)**: cache a node's prefix and suffix child products for the round, since every walk that passes a polytomy hub rebuilds them

## Fix now

- **[kb/issues/H-optimize-regraft-sparse-edge-profile-pairing-underflows.md](issues/H-optimize-regraft-sparse-edge-profile-pairing-underflows.md)**: find the group whose listed and paired sites overlap in `edge_profiles.rs`, reproducible in 45 seconds on `lassa/L/200` at 3 of 4 seeds

## Next

- **[kb/issues/M-optimize-regraft-radius-and-iteration-cap-leave-likelihood-on-the-table.md](issues/M-optimize-regraft-radius-and-iteration-cap-leave-likelihood-on-the-table.md)**: choose defaults for the regraft radius and the regraft phase's iteration cap, which at `2` and `10` give up 130 to 190 log units on `ncov/5000`
- **[kb/issues/M-optimize-regraft-slack-is-an-absolute-count-and-overfilters-diverse-data.md](issues/M-optimize-regraft-slack-is-an-absolute-count-and-overfilters-diverse-data.md)**: scale the slack with the divergence of the data; at `1` it costs 1,099 log units on `lassa/L/50` and hides the radius entirely

## Planned

- **[kb/issues/N-fitch-sparse-representation-cleanups.md](issues/N-fitch-sparse-representation-cleanups.md)**: remove the derived and unused fields of the Fitch and sparse node observation, and the unused edge argument of the backward helpers
