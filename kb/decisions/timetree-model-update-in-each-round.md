# Timetree fits the substitution model again in each refinement round

Each refinement round of `timetree`, and each round of the segment-tree loop of `timetree --segment-trees`, fits the free parameters of the substitution models again on the clock branch lengths of the round: the exchange rates W and the equilibrium frequencies π of the partitions with `--model infer`, and the relative partition rates μ_p with `--partition-rates estimate` and two or more partitions. The rates are fitted at the maximum of the likelihood under a site-weighted mean of 1, and the clock rate and the branch lengths are not rescaled, because the clock-rate step of the round owns the overall scale. The model of each round therefore belongs to the dates of that round, and the model that `timetree` writes is the model of its last round.

**Type**: Scientific change against v0, which fits the substitution model once, before the dating rounds.

**Status**: Approved on 2026-12-04. The Newton steps of the rate step (step 2) were approved on 2026-12-10.

## Rule

### Place in the round

- **Rounds**: `fn refresh_times()` ([packages/treetime/src/timetree/round.rs](../../packages/treetime/src/timetree/round.rs)) runs the marginal update of the round, then the model update (`fn RoundState::update_models()`), then the time inference of the round, which reads the messages of the updated models. The clock-rate step (`fn update_clock_model()`) follows the time inference
- **Segment-tree loop**: `fn run_segment_timetree()` ([packages/treetime/src/timetree/segments.rs](../../packages/treetime/src/timetree/segments.rs)) runs the same model update after the marginal update of each round, at its fixed clock rate
- **Input mode** (`--branch-length-mode input`) has no marginal reconstruction and runs no model update

### Clock branch lengths of a round

The model update reads the branch lengths that the marginal update of the round uses (`fn timetree_branch_lengths()`, [packages/treetime/src/timetree/inference/runner.rs](../../packages/treetime/src/timetree/inference/runner.rs)): for each edge, its clock branch length, or its divergence length when the edge has no clock length. The clock length of an edge is clock_rate * γ_e * max(Δt, 0) of the dates of the previous time inference, blended with the previous clock length by the damping 0.5 of the rounds (`fn blended_clock_branch_lengths()`); the first round reads the undamped lengths of the dates of the initialization ([kb/decisions/timetree-clock-constrained-profile-propagation.md](timetree-clock-constrained-profile-propagation.md)).

### Steps of the model update

`fn update_partition_models()` ([packages/treetime/src/optimize/partition_models.rs](../../packages/treetime/src/optimize/partition_models.rs)) takes the clock lengths by shared reference and receives neither the clock rate nor the divergence lengths, so it cannot change them. It runs three steps on the same lengths:

1. **W and π** of the `infer` partitions: the expected transition counts of the marginal reconstruction (`PartitionSet::transition_counts()`, for dense and sparse partitions), fitted by `fn infer_gtr_group()` ([packages/treetime/src/gtr/infer_gtr/common.rs](../../packages/treetime/src/gtr/infer_gtr/common.rs)) with the default pseudocount of `InferGtrOptions` and up to 1000 iterations of its fixed point, because the fit of one partition can need more than the 40 iterations of the first fit (43 for the third codon position of `data/dengue/2000`) and costs less than a millisecond. The `infer` partitions of one share group that shares W or π (given in `shared_params`, or a default group) are fitted as one group, as in the first fit ([kb/decisions/multi-alignment-partitions.md](multi-alignment-partitions.md#share-groups)). Each new model keeps the current μ_p of its partition, because the scale of the fit belongs to the clock rate. Partitions with a named model keep W and π
2. **μ_p at the constrained maximum**: with two or more partitions and `--partition-rates estimate`, the same condition as in the passes before the rounds (`PartitionRates::estimates()`), `fn fit_rates_at_unit_mean()` ([packages/treetime/src/optimize/constrained_rates.rs](../../packages/treetime/src/optimize/constrained_rates.rs)) maximizes Σ_p ℓ_p(μ_p) under Σ_p w_p μ_p = Σ_p w_p at the W and π of step 1, where w_p is the site count of partition p. The search starts at the current rates divided by their site-weighted mean and takes Newton steps on the plane of the constraint. The first and second derivatives ℓ_p' and ℓ_p'' come from central differences of ℓ_p with the step 1e-4 μ_p. With the curvature c_p = -ℓ_p'', the step d solves ℓ_p' - c_p d_p = λ w_p under Σ_p w_p d_p = 0, which gives the multiplier λ = Σ_p (w_p ℓ_p' / c_p) / Σ_p (w_p² / c_p) and d_p = (ℓ_p' - λ w_p) / c_p. This is the exact Newton step where the Hessian of Σ_p ℓ_p is negative definite on the plane: when every ℓ_p is concave at the current rates, or when one partition is convex and Σ_p w_p² / ℓ_p'' > 0. Elsewhere the step takes c_p = |ℓ_p''|, floored at 1e-12 of the largest, which keeps it an ascent direction on the plane. A step changes no rate by more than half of its value, and a backtracking line search halves it until Σ_p ℓ_p rises by at least 1e-4 of the gain that its slope predicts. The search stops when the gain that the Newton model predicts is at most 1e-9 nats, when no step along the direction raises Σ_p ℓ_p, or after 100 steps, and warns when the predicted gain is still above 1e-3 nats. Every step stays on the plane, so the final division by the site-weighted mean removes only rounding. At the maximum, λ is the common slope ℓ_p' / w_p of all partitions. The run log gives the rates, λ and the number of Newton steps at info level. The clock rate, the clock lengths, the divergence lengths and the indel rates keep their values, with an estimated and with a fixed clock rate. A run with one partition has no rate step and keeps its μ, also the given `mu` of a named model
3. **Marginal update** with the updated models on the same clock lengths, whose messages the time inference of the round reads

The sparse counter ([packages/treetime/src/partition/marginal/sparse/transition_counts.rs](../../packages/treetime/src/partition/marginal/sparse/transition_counts.rs)) counts the variable sites with their profiles and each shared profile with its site count, and gives the counts of the dense counter on the same messages.

### Scale

With one partition, μ keeps its value (1 for an `infer` model, the given `mu` of a named model) and the clock-rate step is the only rate step. With several partitions, the site-weighted mean of μ_p stays 1, so the branch lengths and the clock rate keep the unit of expected substitutions per site averaged over all sites ([kb/decisions/multi-alignment-partitions.md](multi-alignment-partitions.md#relative-rates)). The rate of partition p per year is μ_p times the clock rate of the run.

### Written model

The final time inference and the final reconstruction use the models of the last round, and `--output-model` writes them ([kb/decisions/timetree-final-reconstruction-on-the-written-dates.md](timetree-final-reconstruction-on-the-written-dates.md)).

## Reference behavior

- **v0** fits the model once, in the first branch-length optimization: `optimize_tree(infer_gtr=infer_gtr, max_iter=1)` ([packages/legacy/treetime/treetime/treetime.py#L243](../../packages/legacy/treetime/treetime/treetime.py#L243)) calls `infer_gtr(..., normalized_rate=True)` ([packages/legacy/treetime/treetime/treeanc.py#L1308-L1309](../../packages/legacy/treetime/treetime/treeanc.py#L1308-L1309)), and in input mode `infer_ancestral_sequences(infer_gtr=infer_gtr)` ([packages/legacy/treetime/treetime/treetime.py#L235-L239](../../packages/legacy/treetime/treetime/treetime.py#L235-L239)). The rounds ([packages/legacy/treetime/treetime/treetime.py#L307-L380](../../packages/legacy/treetime/treetime/treetime.py#L307-L380)) call `infer_ancestral_sequences('ml')` without `infer_gtr` (#L342-L349), so W, π and μ keep the values of the first fit. v0 has no partitions
- **v1** diverges: the first fit stays (from Fitch counts on the input tree, then the rate steps of the passes before the rounds), and every round fits again

## Why

- **Only rate times time is identified**: the likelihood of a partition depends on μ_p * clock_rate * γ_e * Δt ([Felsenstein 1981](https://doi.org/10.1007/BF01734359); Yang 2014, _Molecular Evolution: A Statistical Approach_, ch. 1 and 10). One overall scale is free. The model keeps the site-weighted mean of μ_p at 1 and the clock rate carries the scale, the convention of BEAST and of TreeTime ([Sagulenko, Puller and Neher 2018](https://doi.org/10.1093/ve/vex042)). With one partition, a fit of μ is the clock-rate step that already runs in each round
- **Partitions**: partitions share the branch lengths and differ by rate multipliers μ_p ([Yang 1996](https://doi.org/10.1007/BF02352289)). The rates are fitted under the constraint Σ_p w_p μ_p = Σ_p w_p, because the round keeps the clock rate and the clock lengths, so a division of the unconstrained rates by m changes the likelihood whenever m is other than 1. In the Poisson regime, the log-likelihood of partition p is k_p ln μ_p - μ_p E_p with exposure E_p = w_p L on a shared tree, and the constrained maximum is the unconstrained maximum divided by m, at λ = L (m - 1). Saturation, and missing data that differ between partitions, make the two differ: on `data/dengue/2000` with codon positions and 4 gamma rate categories (a setting since removed, [kb/decisions/remove-discrete-gamma-rate-variation.md](remove-discrete-gamma-rate-variation.md)), the divided unconstrained rates lay up to 8.4 standard errors of ln μ_p from the constrained maximum
- **Expected counts**: W and π come from the expected substitution counts and dwell times of the marginal reconstruction with the run's pseudocount ([Puller, Sagulenko and Neher 2020](https://doi.org/10.1093/ve/veaa066)), the update that `fn refine_gtr()` of `mugration` also uses.
- **The model belongs to the dates**: the first fit uses Fitch counts on the input or divergence branch lengths, which miss multiple changes on long branches ([kb/algo/gtr.md](../algo/gtr.md#rate-estimation-in-ancestral-and-homoplasy)), and the dating replaces those lengths by clock lengths. The rate steps maximize the likelihood on fixed branch lengths, but the round as a whole maximizes no single objective (damped clock lengths, a clock rate from the regression or from the time likelihood). The reason for the update is that the model of each round belongs to the current dates, not a monotone ascent of the likelihood

## Limitations

- `fn ConvergenceMetrics::has_converged()` ([packages/treetime/src/timetree/convergence/metrics.rs](../../packages/treetime/src/timetree/convergence/metrics.rs)) reads only the change of the node times, so a model that changes in each round can make the loop run more rounds. On `data/flu/h3n2/200`, `data/ebola/362` and `data/dengue/2000` (codon positions), the model update changes neither the number of rounds nor whether the loop converges
- The search finds a local maximum on the plane, uphill from the rates of the previous round. Where saturation gives Σ_p ℓ_p several local maxima on the plane, it can miss the global one
- The update takes most of the round time on datasets with several partitions ([kb/issues/N-timetree-model-update-dominates-the-round-time.md](../issues/N-timetree-model-update-dominates-the-round-time.md))
- On `data/dengue/2000` with codon positions, the rates alternate between the odd and the even rounds (noncoding about 1.0835 and 1.0870 in rounds 3 to 10), by less than the standard error of ln μ_p (0.020 for noncoding). That loop does not converge in 10 rounds with or without the model update

## Verification

- **Constrained maximum**: a cherry with known branch lengths, JC69, two partitions with given p-distances, with an unconstrained mean below 1, above 1, and with the constrained maximum of one partition past the inflection point of its log-likelihood, where ℓ_p'' > 0 and no multiplier gives the maximum: the rates equal the constrained maximum within a relative 1e-6, and their site-weighted mean is 1 (`test_update_partition_models_maximizes_the_log_lh_under_a_unit_site_weighted_mean`). The test finds the maximum of the closed-form JC69 log-likelihood of the cherry on the constraint line, on a grid of 10⁵ points refined by 200 golden-section steps. The multiplier search that the Newton steps replace stops 7 % off on the case past the inflection point
- **Newton step**: where two partitions are convex, the step keeps the site-weighted sum and ascends (`test_newton_step_ascends_along_the_constraint_where_two_log_likelihoods_are_convex` in `packages/treetime/src/optimize/constrained_rates.rs`)
- **One partition**: a named model keeps its given μ (`test_update_partition_models_one_partition_keeps_the_given_rate_of_a_named_model`); an `infer` model keeps μ = 1, and W and π equal the fit of `infer_gtr_group()` on the expected counts of the same reconstruction (`test_update_partition_models_one_partition_keeps_rate_and_fits_w_and_pi_from_expected_counts`)
- **Recovery**: two partitions of 3000 simulated JC69 sites with a true rate ratio of 3 give a ratio within 4 standard errors of 3 (`test_update_partition_models_recovers_a_simulated_rate_ratio`)

These tests are in `packages/treetime/src/optimize/__tests__/test_update_partition_models.rs`. A refinement round with two partitions and an unconstrained mean m other than 1 leaves the divergence lengths bit-equal, with a fixed and with an estimated clock rate (`test_round_model_update_keeps_the_divergence_lengths` in `packages/treetime/src/timetree/__tests__/test_round.rs`). The expected counts of the sparse counter equal those of the dense counter on the same messages (`packages/treetime/src/partition/marginal/__tests__/test_transition_counts_dense_sparse.rs`).

## Related

- [kb/decisions/timetree-final-reconstruction-on-the-written-dates.md](timetree-final-reconstruction-on-the-written-dates.md)
- [kb/decisions/multi-alignment-partitions.md](multi-alignment-partitions.md)
- [kb/decisions/remove-discrete-gamma-rate-variation.md](remove-discrete-gamma-rate-variation.md)
- [kb/decisions/model-document-reuse.md](model-document-reuse.md)
