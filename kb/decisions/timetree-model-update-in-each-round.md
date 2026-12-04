# Timetree fits the substitution model again in each refinement round

Each refinement round of `timetree`, and each round of the segment-tree loop of `timetree --segment-trees`, fits the free parameters of the substitution models again on the clock branch lengths of the round: the exchange rates W and the equilibrium frequencies π of the partitions with `--model infer`, the relative partition rates μ_p with `--partition-rates estimate` and two or more partitions, and the gamma shape α with `--gamma-categories`. The rates are then normalized to a site-weighted mean of 1, and the clock rate and the branch lengths are not rescaled, because the clock-rate step of the round owns the overall scale. The model of each round therefore belongs to the dates of that round, and the model that `timetree` writes is the model of its last round.

**Type**: Scientific change against v0, which fits the substitution model once, before the dating rounds.

**Status**: Approved on 2026-12-04.

## Rule

### Place in the round

- **Rounds**: `fn refresh_times()` ([packages/treetime/src/timetree/round.rs](../../packages/treetime/src/timetree/round.rs)) runs the marginal update of the round, then the model update (`fn RoundState::update_models()`), then the time inference of the round, which reads the messages of the updated models. The clock-rate step (`fn update_clock_model()`) follows the time inference
- **Segment-tree loop**: `fn run_segment_timetree()` ([packages/treetime/src/timetree/segments.rs](../../packages/treetime/src/timetree/segments.rs)) runs the same model update after the marginal update of each round, at its fixed clock rate
- **Input mode** (`--branch-length-mode input`) has no marginal reconstruction and runs no model update

### Clock branch lengths of a round

The model update reads the branch lengths that the marginal update of the round uses (`fn timetree_branch_lengths()`, [packages/treetime/src/timetree/inference/runner.rs](../../packages/treetime/src/timetree/inference/runner.rs)): for each edge, its clock branch length, or its divergence length when the edge has no clock length. The clock length of an edge is clock_rate * γ_e * max(Δt, 0) of the dates of the previous time inference, blended with the previous clock length by the damping 0.5 of the rounds (`fn blended_clock_branch_lengths()`); the first round reads the undamped lengths of the dates of the initialization ([kb/decisions/timetree-clock-constrained-profile-propagation.md](timetree-clock-constrained-profile-propagation.md)).

### Steps of the model update

`fn update_partition_models()` ([packages/treetime/src/optimize/partition_models.rs](../../packages/treetime/src/optimize/partition_models.rs)) takes the clock lengths by shared reference and receives neither the clock rate nor the divergence lengths, so it cannot change them. It runs four steps on the same lengths:

1. **W and π** of the `infer` partitions: the expected transition counts of the marginal reconstruction (`PartitionSet::transition_counts()`, for dense and sparse partitions and for gamma mixtures), fitted by `fn infer_gtr_group()` ([packages/treetime/src/gtr/infer_gtr/common.rs](../../packages/treetime/src/gtr/infer_gtr/common.rs)) with the default pseudocount of `InferGtrOptions`. Two or more `infer` partitions that share W or π (`--shared-params`, or the default of the partition scheme) are fitted as one group, as in the first fit ([kb/decisions/multi-alignment-partitions.md](multi-alignment-partitions.md#shared-model-parameters)). Each new model keeps the current μ_p of its partition, because the scale of the fit belongs to the clock rate. Partitions with a named model keep W and π
2. **μ_p and α**: `fn step_partition_rates()` ([packages/treetime/src/optimize/partition_rates.rs](../../packages/treetime/src/optimize/partition_rates.rs)) runs the rate step of each partition (`RateRangeEdge::LowerCostEnd`) when the run has two or more partitions and `--partition-rates estimate`, and the α step for each partition or shared-shape group with gamma categories, with the rules of the passes before the rounds ([kb/decisions/discrete-gamma-rate-variation.md](discrete-gamma-rate-variation.md))
3. **Normalization**: with two or more partitions and `--partition-rates estimate`, the same condition as in the passes before the rounds (`PartitionRates::estimates()`), `fn normalize_partition_rates()` divides every μ_p by their site-weighted mean m, and the run log gives the rates and m at info level. The clock rate, the clock lengths, the divergence lengths and the indel rates keep their values, with an estimated and with a fixed clock rate. A run with one partition keeps its μ, also the given `mu` of a named model
4. **Marginal update** with the updated models on the same clock lengths, whose messages the time inference of the round reads

For a gamma mixture, the expected counts of each rate category r_k use the kernel of the category model at the effective branch length, weight each site by the posterior probability of the category, and count the dwell times at r_k times the branch length, so W, π and μ stay in the unit of the base model (`fn count_dense_mixture_transitions()` and `fn count_sparse_mixture_transitions()` in [packages/treetime/src/partition/marginal/mixture/transition_counts.rs](../../packages/treetime/src/partition/marginal/mixture/transition_counts.rs)). The sparse counter ([packages/treetime/src/partition/marginal/sparse/transition_counts.rs](../../packages/treetime/src/partition/marginal/sparse/transition_counts.rs)) counts the variable sites with their profiles and each shared profile with its site count, and gives the counts of the dense counter on the same messages.

### Scale

With one partition, μ keeps its value (1 for an `infer` model, the given `mu` of a named model) and the clock-rate step is the only rate step. With several partitions, the site-weighted mean of μ_p stays 1, so the branch lengths and the clock rate keep the unit of expected substitutions per site averaged over all sites ([kb/decisions/multi-alignment-partitions.md](multi-alignment-partitions.md#relative-rates)). The rate of partition p per year is μ_p times the clock rate of the run.

### Written model

The final time inference and the final reconstruction use the models of the last round, and `--output-model` writes them ([kb/decisions/timetree-final-reconstruction-on-the-written-dates.md](timetree-final-reconstruction-on-the-written-dates.md)).

## Reference behavior

- **v0** fits the model once, in the first branch-length optimization: `optimize_tree(infer_gtr=infer_gtr, max_iter=1)` ([packages/legacy/treetime/treetime/treetime.py#L243](../../packages/legacy/treetime/treetime/treetime.py#L243)) calls `infer_gtr(..., normalized_rate=True)` ([packages/legacy/treetime/treetime/treeanc.py#L1308-L1309](../../packages/legacy/treetime/treetime/treeanc.py#L1308-L1309)), and in input mode `infer_ancestral_sequences(infer_gtr=infer_gtr)` ([packages/legacy/treetime/treetime/treetime.py#L235-L239](../../packages/legacy/treetime/treetime/treetime.py#L235-L239)). The rounds ([packages/legacy/treetime/treetime/treetime.py#L307-L380](../../packages/legacy/treetime/treetime/treetime.py#L307-L380)) call `infer_ancestral_sequences('ml')` without `infer_gtr` (#L342-L349), so W, π and μ keep the values of the first fit. v0 has no partitions and no gamma rate variation
- **v1** diverges: the first fit stays (from Fitch counts on the input tree, then the rate and α steps of the passes before the rounds), and every round fits again

## Why

- **Only rate times time is identified**: the likelihood of a partition depends on μ_p * clock_rate * γ_e * Δt ([Felsenstein 1981](https://doi.org/10.1007/BF01734359); Yang 2014, _Molecular Evolution: A Statistical Approach_, ch. 1 and 10). One overall scale is free. The model keeps the site-weighted mean of μ_p at 1 and the clock rate carries the scale, the convention of BEAST and of TreeTime ([Sagulenko, Puller and Neher 2018](https://doi.org/10.1093/ve/vex042)). With one partition, a fit of μ is the clock-rate step that already runs in each round
- **Partitions**: partitions share the branch lengths and differ by rate multipliers μ_p ([Yang 1996](https://doi.org/10.1007/BF02352289)). In the Poisson regime, the log-likelihood of partition p is k_p ln μ_p - μ_p E_p, and its exposure E_p is proportional to its site count w_p on a shared tree. The maximum under the constraint Σ w_p μ_p = 1 is then the free maximum divided by one factor, so the normalization of the free fit gives the constrained fit. Saturation, and missing data that differ between partitions, make the two differ
- **Expected counts**: W and π come from the expected substitution counts and dwell times of the marginal reconstruction with the run's pseudocount ([Puller, Sagulenko and Neher 2020](https://doi.org/10.1093/ve/veaa066)), the update that `fn refine_gtr()` of `mugration` also uses. For a gamma category with rate r_k, the expected count of changes from j to i is μ r_k π_i W_ij times the time spent in state j, so all categories share W, π and μ when their dwell times are weighted by r_k
- **The model belongs to the dates**: the first fit uses Fitch counts on the input or divergence branch lengths, which miss multiple changes on long branches ([kb/algo/gtr.md](../algo/gtr.md#rate-estimation-in-ancestral-and-homoplasy)), and the dating replaces those lengths by clock lengths. The rate and shape steps maximize the likelihood on fixed branch lengths, but the round as a whole maximizes no single objective (damped clock lengths, a clock rate from the regression or from the time likelihood). The reason for the update is that the model of each round belongs to the current dates, not a monotone ascent of the likelihood

## Limitations

- `fn ConvergenceMetrics::has_converged()` ([packages/treetime/src/timetree/convergence/metrics.rs](../../packages/treetime/src/timetree/convergence/metrics.rs)) reads only the change of the node times, so a model that changes in each round can make the loop run more rounds. On `data/flu/h3n2/200`, `data/ebola/362` and `data/dengue/2000` (codon positions, with and without `--gamma-categories 4`), the model update changes neither the number of rounds nor whether the loop converges
- The normalized free fit of the rates is not the constrained maximum when m is far from 1, which gamma rate categories show on `data/dengue/2000` ([kb/issues/M-timetree-normalized-partition-rates-differ-from-the-constrained-maximum.md](../issues/M-timetree-normalized-partition-rates-differ-from-the-constrained-maximum.md))
- The GTR fit on the expected counts does not converge on `data/dengue/2000` with codon positions ([kb/issues/M-timetree-round-gtr-fit-does-not-converge-on-dengue-codon-positions.md](../issues/M-timetree-round-gtr-fit-does-not-converge-on-dengue-codon-positions.md)), and the update takes most of the round time on datasets with several partitions ([kb/issues/N-timetree-model-update-dominates-the-round-time.md](../issues/N-timetree-model-update-dominates-the-round-time.md))
- On `data/dengue/2000` with codon positions, the rates alternate between the even and the odd rounds (noncoding about 1.0826 and 1.0775), by less than the standard error of ln μ_p (0.020 for noncoding). That loop does not converge in 10 rounds with or without the model update

## Verification

- **Closed form**: a cherry with known branch lengths, JC69, two partitions with given p-distances: the ratio of the fitted rates equals the ratio of the closed-form JC69 distances, and the site-weighted mean of the rates is 1 (`test_update_partition_models_fits_the_closed_form_jc69_rate_ratio`)
- **One partition**: a named model keeps its given μ (`test_update_partition_models_one_partition_keeps_the_given_rate_of_a_named_model`); an `infer` model keeps μ = 1, and W and π equal the fit of `infer_gtr_group()` on the expected counts of the same reconstruction (`test_update_partition_models_one_partition_keeps_rate_and_fits_w_and_pi_from_expected_counts`)
- **Rate and shape step**: before the normalization, the step does not lower the log-likelihood on fixed clock lengths (`test_update_partition_models_rate_and_shape_step_does_not_lower_the_log_lh`)
- **Recovery**: two partitions of 3000 simulated JC69 sites with a true rate ratio of 3 give a ratio within 4 standard errors of 3 (`test_update_partition_models_recovers_a_simulated_rate_ratio`)

These tests are in `packages/treetime/src/optimize/__tests__/test_update_partition_models.rs`. A refinement round with two partitions and a normalization factor other than 1 leaves the divergence lengths bit-equal, with a fixed and with an estimated clock rate (`test_round_model_update_keeps_the_divergence_lengths` in `packages/treetime/src/timetree/__tests__/test_round.rs`). The expected counts of the sparse counter equal those of the dense counter on the same messages (`packages/treetime/src/partition/marginal/__tests__/test_transition_counts_dense_sparse.rs`), and the mixture counter matches closed-form JC69 counts on a cherry (`packages/treetime/src/partition/marginal/mixture/__tests__/test_mixture_transition_counts.rs`).

## Related

- [kb/decisions/timetree-final-reconstruction-on-the-written-dates.md](timetree-final-reconstruction-on-the-written-dates.md)
- [kb/decisions/multi-alignment-partitions.md](multi-alignment-partitions.md)
- [kb/decisions/discrete-gamma-rate-variation.md](discrete-gamma-rate-variation.md)
- [kb/decisions/model-document-reuse.md](model-document-reuse.md)
