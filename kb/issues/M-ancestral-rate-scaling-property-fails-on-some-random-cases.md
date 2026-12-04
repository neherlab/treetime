# Rate scaling property of ancestral reconstruction fails on some random cases

The property test `test_prop_ancestral_rate_preserves_the_likelihood_under_branch_scaling` ([`packages/treetime/src/ancestral/__tests__/test_prop_ancestral_rate.rs`](../../packages/treetime/src/ancestral/__tests__/test_prop_ancestral_rate.rs)) fails on some runs of `just test-rs`. The test scales all branch lengths by a factor, estimates the rate on both trees, and requires the maximum log likelihoods to agree within a relative `1e-8`. Proptest draws new cases on every run, so a run fails only when it draws a case outside this bound, and a rerun usually passes.

## Failing case

Sparse reconstruction (`dense = false`) of a simulated tree of 16 tips with a random GTR model, `mu = 0.003`, 1065 sites, and scale position `0.8019227782737166`:

- Log likelihood before scaling: `-2502.1607044235407`
- Log likelihood after scaling: `-2502.1606136159594`
- Difference: `9.1e-5` nats, a relative `3.6e-8`

To reproduce the case, put this line into `packages/treetime/proptest-regressions/ancestral/__tests__/test_prop_ancestral_rate.txt`, which proptest replays before it draws new cases:

```text
cc 5b55a5432e572c000d7d75cf5cc8c084bd7877da78b37edd4ce0867fa5eb51d1 # shrinks to spec = CaseSpec { seed: 6681324973199660957, sampling: [SampleBatch { tau: 0.0, count: 2 }, SampleBatch { tau: 0.5, count: 4 }, SampleBatch { tau: 1.0, count: 4 }, SampleBatch { tau: 1.5, count: 2 }, SampleBatch { tau: 2.0, count: 4 }], schedule: Piecewise(PiecewiseTc { breaks: [], values: [5.0] }), model: RandomGtr, mu: 0.003, length: 1065 }, dense = false, position = 0.8019227782737166
```

## Cause

Not traced. The tolerance rests on the claim that two rate searches which end within `1e-4` of the optimum in ln mu differ in log likelihood by at most about `n * 1e-8` for `n` substitutions, and that `n * 1e-8` stays below a relative `1e-8` of the log likelihood. The failing case breaks one of these two assumptions: either the search ends farther from the optimum than `1e-4`, or the scaled tree changes the likelihood by more than the search error (for example through a branch length floor).

## Resolution

- Trace the failing case: compare the two estimated rates with the optimum of a fine scan over ln mu, and check whether scaling moves a branch below a length floor
- Fix the search or the scaling, or derive the tolerance from the search precision of each case. Keep `1e-8` until the trace shows which bound holds
