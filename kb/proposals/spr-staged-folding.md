# Coarser profile folding in early SPR rounds

> [!NOTE]
> Deferred. The [tolerance study](../reports/2026-12-29-fold-tolerance-spr.md) and [group-folding experiments](../reports/2026-12-31-sparse-streamlining-profile-and-group-folding.md) give little reason to relax the default. A staged run with a final standard refit would still be a distinct experiment.

> Proposal, 2026-12-29. An experiment for [SPR inside optimize](../features/optimize.md). The standard tolerances remain unchanged.

## Question

Can the first SPR cycle find most improving moves with fewer explicit profiles and ranged tables, then let a standard cycle recover small improvements? The [SPR measurements](../reports/2026-12-29-spr-rounds.md) put about 70% of search time in message walks after the cheaper attachment fit. Folding a row in one message may save work in every product that consumes it. Tables required by the layout survive regardless of tolerance.

The risk is losing a useful move early. On the Ebola tree, lowering the gain threshold let small moves through that opened a gain of 8.258 log units in the next round. Measure the final tree as well as the first round.

## Two stages

Let L be the total number of sites across all partitions sharing the tree. Use the same L in each partition, as for the branch-length scale of one mutation.

| Stage | Maximum absolute log ratio | Maximum absolute probability difference |
| --- | ---: | ---: |
| First SPR cycle | 0.1 | 0.1 / L |
| Subsequent SPR cycles and final optimization | 1e-3 for log rows only | 1e-8 |

Use the [production rule](../decisions/sparse-fold-relative-tolerance.md) as the control. In the proposed first cycle apply the ratio limit to log rows only. In both stages zero matches only zero. The coarse absolute limit is about 5.3e-6 at 19,000 sites and 5e-7 at 200,000 sites. For one message, summing the allowed absolute discrepancy in one probability component over L sites gives at most 0.1 from that folding step. This gives no bound on accumulated likelihood or gain error.

Keep the sequence objective, model, search radius, slack, shortlist, length fitting and acceptance settings identical to the standard run. In particular, start with `min_gain = 1e-3`. Only the profile folding tolerances change.

## Schedule

1. Fit lengths and rates at standard tolerance with the other topology operations off. Save the settled tree and its standard sequence log-likelihood as a checkpoint.
2. Set coarse tolerances on every sparse partition. Run a full backward and forward pass on the same tree, lengths and rates. Its likelihood is the baseline for the first coarse round.
3. Search, select, apply and check each batch at coarse tolerance, including any halving attempts. Reuse the accepted batch's messages and likelihood for the next search. Keep rates fixed. End this stage when a round accepts nothing or the round cap is reached.
4. Restore the original tolerances. Rebuild both directions from the current sparse observations and compare the resulting standard likelihood with the checkpoint. If it is worse, restore the checkpoint. If no move was accepted, reuse the checkpoint directly.
5. Resume the standard schedule. Refit lengths and rates if the topology changed, then run at least one complete standard SPR search. Only an empty **standard** cycle can signal convergence. Keep standard folding through the final optimization with the requested indel policy.

Count the coarse cycle against `--spr-max-cycles` and reserve at least one cycle for standard search. With a budget of one cycle, use standard folding throughout. Preserve the existing skip conditions. Never return to coarse folding after tightening.

## Passes and state

Changing the tolerance on an existing message cannot recover discarded profiles or reconstruct the groups of ranges. Rebuild the messages at each transition, including entry into the coarse stage. Within a stage the ordinary pass that evaluates each attempted batch is enough. Coarse search with standard acceptance would require rebuilding coarse messages after every accepted batch.

The checkpoint must restore the graph, names, lengths, partition observations and node states, models and rates together. Reuse existing state where possible. If messages are dropped to save memory, rebuild them on rollback. Discard candidates and reset convergence history at each transition. Record the tolerance with each likelihood in the trace and compute gains only within a common tolerance. Report the net gain of the coarse stage using its two standard evaluations.

## Experiment

First compare a standard-only run with the two-stage run on the same starting trees and cycle budget. Use the [rounds report](../reports/2026-12-29-spr-rounds.md) settings on Ebola and RSV, then include a longer alignment and a partitioned case. If the trade-off warrants a sweep, also try `(0.01, 0.01 / L)` and `(0.1, 1 / L)` for the first cycle.

- Count explicit rows, ranged tables and ranges in stored and temporary messages. Separate tables required by the layout from those retained by the probability test.
- On the same starting tree, compare candidate membership, ranking and gain errors near the acceptance threshold. Rescore the same moves at the same lengths to isolate folding error from changes in fitting.
- Record accepted moves, fallback attempts, checkpoint restores, rounds, full passes, peak memory and time per stage. Include empty rounds, tolerance transitions and the final standard search in total time.
- Score both final topologies after the same standard branch-length fit under the same model. Report the likelihood difference and end-to-end speedup. A faster first cycle alone does not justify a default change.

## Regression tests

- At each transition, compare the baseline and candidate scores with a fresh pass at the destination tolerance on the same state.
- Force an empty coarse round and verify that the standard search still runs. Exercise both cycle and round limits.
- Force rollback and check that the next standard search reproduces the checkpoint's candidates and scores.
- Split one alignment into unequal partitions and verify the shared absolute tolerance. Check that the original tolerances are restored before final optimization.
