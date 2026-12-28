# Mugration (Discrete Trait Reconstruction)

Discrete trait ancestral reconstruction treats categorical metadata (locations, hosts, lineages) as characters evolving on the phylogeny. The term "mugration" (mutation + migration) reflects the model: transitions between discrete states are treated like substitutions using GTR-like machinery.

---

## Discrete Marginal Reconstruction

Felsenstein pruning (<a id="cite-1"></a>[Felsenstein 1981](https://doi.org/10.1007/BF01734359) [[1](#ref-1)]) applied to discrete categorical traits rather than nucleotide sequences. The algorithm is identical to marginal ML ancestral reconstruction but operates on a discrete state alphabet (e.g., country names) with a GTR-like transition matrix.

v1: shared marginal passes in [`packages/treetime/src/partition/marginal/shared/`](../../packages/treetime/src/partition/marginal/shared/) with the discrete partition in [`packages/treetime/src/partition/marginal/discrete/partition.rs`](../../packages/treetime/src/partition/marginal/discrete/partition.rs), reached through the GTR refinement (see [Architecture](#architecture)).
v0: [`packages/legacy/treetime/treetime/wrappers.py#L653-L811`](../../packages/legacy/treetime/treetime/wrappers.py#L653-L811).

Key functions: `refine_gtr()`, `PartitionMarginalDiscrete::new()`, `PartitionMarginalDiscrete::state_posteriors()`.

### Algorithm

The trait states are a `struct StateAlphabet` of names ([`packages/treetime/src/alphabet/state_alphabet.rs#L10`](../../packages/treetime/src/alphabet/state_alphabet.rs#L10)): sorted, unique, with at least 2 states. The states are names, not ASCII characters, so the number of states has no limit other than memory, and non-ASCII names (`Côte d'Ivoire`, `北京`) are valid. The GTR `pi` and `W`, the profiles, and the outputs use the order of the state alphabet. The missing-data value (`--missing-data`, default `?`) is a metadata convention of the mugration front and is not a state.

`fn leaf_observations()` ([`packages/treetime/src/mugration/leaf_observations.rs#L12`](../../packages/treetime/src/mugration/leaf_observations.rs#L12)) gives each leaf an `enum StateObservation { Known(usize), Unknown }` ([`packages/treetime/src/partition/marginal/discrete/partition.rs#L97`](../../packages/treetime/src/partition/marginal/discrete/partition.rs#L97)). Initialization (`PartitionMarginalDiscrete::new()` in [`packages/treetime/src/partition/marginal/discrete/partition.rs#L21`](../../packages/treetime/src/partition/marginal/discrete/partition.rs#L21), profiles from `fn leaf_profile()` at [#L84-L94](../../packages/treetime/src/partition/marginal/discrete/partition.rs#L84-L94)) stores one profile per leaf, and every backward pass starts from it:

For each leaf node:

- Known trait: Create delta profile (one-hot encoding). `profile[i] = 1.0` where `i` is the observed state index, `0.0` elsewhere.
- Unknown trait (the missing-data value, or no metadata row): `profile[i] = 1.0` for all states, as v0 (`mugration_GTR.profile_map[missing_char] = np.ones(n_states)`, [`packages/legacy/treetime/treetime/wrappers.py#L767`](../../packages/legacy/treetime/treetime/wrappers.py#L767)).

This follows Felsenstein's treatment of ambiguous data: the likelihood of an unknown state is 1 for every possible state, so the leaf contributes a factor of 1 and the tree likelihood marginalizes over it. A profile of `1/n_states` gives the same posteriors but lowers the log-likelihood by `ln(n_states)` per missing leaf.

Backward pass (postorder, leaves to root) (`fn IndexedBackwardPass::node` [packages/treetime/src/partition/marginal/shared/pass.rs#L171-L248](../../packages/treetime/src/partition/marginal/shared/pass.rs#L171-L248)):

For each node in postorder:

1. If leaf: use initialized profile directly
2. If internal: combine child messages via element-wise product in log space
   ```
   log_profile = sum_c log(msg_from_child_c)
   profile = normalize(exp(log_profile))
   ```
3. If root: weight by equilibrium frequencies `pi`
   ```
   profile = normalize(profile * pi)
   ```
4. If not root: propagate message to parent via transition matrix
   ```
   msg_from_child[j] = sum_i profile[i] * P(j->i|t)
   ```
   where `P = exp(Q*t)` is the transition probability matrix for effective branch length `t` (at least `1e-3`).

Forward pass (preorder, root to leaves) (`fn IndexedForwardPass::node` [packages/treetime/src/partition/marginal/shared/pass.rs#L421-L460](../../packages/treetime/src/partition/marginal/shared/pass.rs#L421-L460)):

For each node in preorder:

1. If root: profile already computed
2. If non-root: combine incoming message from parent with message to parent
   ```
   profile = normalize(msg_to_parent * propagated_msg_from_parent)
   ```
   where `propagated_msg_from_parent = exp(Q*t) . msg_to_child`
3. Compute outgoing `msg_to_child` for each child edge:
   ```
   msg_to_child = normalize(profile / msg_from_child)
   ```

Trait assignment (`fn PartitionMarginalDiscrete::state_posteriors()` [packages/treetime/src/partition/marginal/discrete/partition.rs#L49-L69](../../packages/treetime/src/partition/marginal/discrete/partition.rs#L49-L69)):

After the final marginal update, each node has a posterior probability distribution over states. `StatePosterior::new()` ([packages/treetime/src/partition/marginal/discrete/state_posterior.rs#L19-L30](../../packages/treetime/src/partition/marginal/discrete/state_posterior.rs#L19-L30)) computes one `struct StatePosterior { state, profile, entropy }` per node: the assigned trait is the first state within `1e-10` of the maximum (`most_likely_state()`), and the entropy is `-Σ p ln(p)` over positive probabilities. Every node has a posterior, leaves with an unknown trait included (v0 `reconstruct_tip_states=True`).

### Missing Data Handling

Leaves with unknown traits are valid reconstruction targets. A leaf is unknown in two cases:

- The metadata row holds the missing-data value: explicit missing data, no warning
- The leaf has no metadata row: the run continues, with one warning per leaf and one warning with their count from `fn warn_leaves_without_data()` ([packages/treetime/src/ancestral/attach.rs#L57-L78](../../packages/treetime/src/ancestral/attach.rs#L57-L78)), the warning owner that the sequence commands use for leaves without a sequence. As in v0 ([packages/legacy/treetime/treetime/wrappers.py#L777-L782](../../packages/legacy/treetime/treetime/wrappers.py#L777-L782)), no limit applies to the share of such leaves; the one-third limit of the sequence commands is a separate step of `fn complete_alignment_for_leaves()`

Metadata rows are paired with leaves by name in `fn pair_trait_rows()` ([packages/treetime/src/mugration/trait_pairing.rs#L7](../../packages/treetime/src/mugration/trait_pairing.rs#L7)), which returns a `struct TraitPairing` with the trait of each leaf, the observed values (unmatched rows included), the repeated names, and the unmatched rows.

For an unknown leaf:

- The all-ones profile lets the tree context inform the inference
- After forward-backward, the posterior reflects phylogenetic signal from neighboring nodes
- Assigned trait is the most likely state given tree structure

This is analogous to `--impute-missing-data` in the ancestral command but applied to discrete traits rather than nucleotide ambiguities.

Supporting references for missing data treatment:

- <a id="cite-2"></a>[Felsenstein 2003](https://openlibrary.org/books/OL8127124M/Inferring_Phylogenies) [[2](#ref-2)], p. 255: ambiguous states receive likelihood 1.0 for all possibilities
- PastML (<a id="cite-3"></a>[Ishikawa et al. 2019](https://doi.org/10.1093/molbev/msz131) [[3](#ref-3)]): "unknown states can be omitted and will be estimated during analysis"
- BEAST UTM model (<a id="cite-4"></a>[Vaiente and Scotch 2020](https://doi.org/10.1016/j.meegid.2020.104501) [[4](#ref-4)]): extends to prior probability distributions over uncertain tip states

---

## Architecture

The discrete partition (`struct PartitionMarginalDiscrete`) implements the shared `trait MarginalPasses` [packages/treetime/src/partition/marginal/shared/update.rs#L12](../../packages/treetime/src/partition/marginal/shared/update.rs#L12). Its passes call the shared `fn indexed_backward` and `fn indexed_forward` with `IndexedKind::Discrete` [packages/treetime/src/partition/marginal/discrete/partition.rs#L77-L81](../../packages/treetime/src/partition/marginal/discrete/partition.rs#L77-L81). Discrete traits are `Array2(1, n_states)` profiles stored in the same `DenseNodeState` type as dense sequence inference. A discrete leaf reads its observed profile in `fn discrete_leaf_backward` [packages/treetime/src/partition/marginal/shared/pass.rs#L268-L282](../../packages/treetime/src/partition/marginal/shared/pass.rs#L268-L282). The forward pass skips the indel and sequence step for the discrete kind [packages/treetime/src/partition/marginal/shared/pass.rs#L398](../../packages/treetime/src/partition/marginal/shared/pass.rs#L398).

Mugration is an ancestral reconstruction of one discrete trait. `fn run()` ([packages/treetime/src/mugration/pipeline.rs#L26-L145](../../packages/treetime/src/mugration/pipeline.rs#L26-L145)) builds only what is specific to traits: the state alphabet from the observed values and the weight keys, the weight coverage check, `pi`, the start GTR, the leaf observations, and the partition. It then calls `fn refine_gtr()`, which runs a marginal update under the start model and the GTR refinement on the passes that the discrete partition shares with the dense sequence partition. Last, it reads the state posteriors. `struct MugrationOutput { graph, gtr, states, posteriors }` carries the result to the writers.

The ancestral command types (`enum MarginalReconstruction`, `enum AncestralPartition`, `struct PartitionResult`) stay sequence-only: the discrete partition reaches the shared code through the generic `refine_gtr()` and the shared passes.

GTR refinement lives in `fn refine_gtr()` ([packages/treetime/src/gtr/refinement.rs#L44-L105](../../packages/treetime/src/gtr/refinement.rs#L44-L105)), generic over `trait TransitionCounts`; mugration is its only caller. A `struct GtrRefinement { iterations, inference, sampling_bias_correction }` selects the run.

The writers of every output (traits table, trait-probabilities table, augur node data, Auspice JSON, Newick and Nexus comments) read the state posteriors through `struct TreeTraits { attribute, states, posteriors, ambiguity, demes }` ([packages/app-output/src/annotated_graph.rs#L92-L98](../../packages/app-output/src/annotated_graph.rs#L92-L98)) and compute no argmax or entropy. The branch transition label (`parent → child`) has one owner, `fn trait_change()` ([packages/app-output/src/trait_annotations.rs#L16-L27](../../packages/app-output/src/trait_annotations.rs#L16-L27)), and the confidence filter (`> 0.001`) has one owner, `fn build_confidence_map()` ([packages/app-output/src/trait_annotations.rs#L9-L14](../../packages/app-output/src/trait_annotations.rs#L9-L14)). Writers that include probabilities or entropy use full precision ([kb/decisions/trait-probabilities-written-at-full-precision.md](../decisions/trait-probabilities-written-at-full-precision.md)).

---

## GTR Model Construction

Constructs a GTR-like transition model for discrete traits.

v1: `fn run` [packages/treetime/src/mugration/pipeline.rs#L84-L134](../../packages/treetime/src/mugration/pipeline.rs#L84-L134).

Start model:

- Equilibrium frequencies `pi`: uniform (1/n_states) or from the weights file (fixed during refinement); optional pseudo-count smoothing with `--smooth-initial-pi`. `fn compute_pi_from_weights()` divides each weight by the sum of the weights, as v0, and a state without a weight takes the mean weight. When the sum overflows to infinity, it first divides the weights by the largest weight. A positive weight whose frequency rounds to zero stops the run with an error
- Exchangeability matrix `W`: uniform (equal exchangeabilities), rate `Mu::FromMatrix(1.0)`

Refinement spec: `GtrRefinement { iterations: --model-iterations (default 5), inference: InferGtrOptions { pc: --pc (default 1.0), fixed_pi: pi of the weights }, sampling_bias_correction: --sampling-bias-correction }`.

Refinement order of `fn refine_gtr()`, the order of v0's `reconstruct_discrete_traits()` ([packages/legacy/treetime/treetime/wrappers.py#L785-L811](../../packages/legacy/treetime/treetime/wrappers.py#L785-L811)):

1. A marginal update under the start model, and the first fit from it
2. A full marginal update under the first fitted model ([packages/treetime/src/gtr/refinement.rs#L72-L78](../../packages/treetime/src/gtr/refinement.rs#L72-L78)), then the first rate step (`fn rate_step()`, backward passes only, `RateRangeEdge::KeepStart`; without a bracket it keeps the start rate with the messages at that rate, [kb/decisions/mugration-rate-step-without-bracket-keeps-start-messages.md](../decisions/mugration-rate-step-without-bracket-keeps-start-messages.md))
3. For each of the `iterations`: a fit, then a rate step. Each fit counts with the forward messages and the root state of the update of step 2, and with the backward messages of the last rate step, as v0's `infer_gtr()` reuses its existing marginal reconstruction
4. The sampling-bias scale, then a final marginal update under the final model

`fn refine_gtr()` logs the log likelihood at the start and at the end.

Pseudo-count smoothing of the initial pi and root state uniform-threshold filtering are opt-in flags (`--smooth-initial-pi`, `--filter-uninformative-root`) that default to v0 behavior.

---

## Confidence Profiles

The `profile` of each `StatePosterior` is the full posterior distribution `profile[n_states]` of a node, in the order of the state alphabet. This enables uncertainty quantification for trait assignments and identification of ambiguous nodes (flat profiles, high entropy). The trait-probabilities table writes the full profile; augur node data and Auspice write the states above 0.001 (`fn build_confidence_map()`) and the entropy.

---

## Output Files

| Suffix                 | Content                                        | v1 Status |
| ---------------------- | ---------------------------------------------- | --------- |
| `.traits.tsv`           | Per-node trait assignments (all nodes)         | Complete  |
| `.nexus` | Newick tree with trait annotations in comments | Complete  |
| `.nwk`   | Newick tree with optional trait annotations   | Complete  |
| `.model.json`             | GTR model parameters                           | Complete  |
| `.trait-probabilities.tsv`       | Per-node posterior distributions (optional)    | Complete  |

---

## Test Coverage

| Test Type          | Location                                                                                                                                                  | Coverage                                                                                                                                  |
| ------------------ | --------------------------------------------------------------------------------------------------------------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------- |
| Golden master      | [`mugration/__tests__/test_gm_mugration.rs`](../../packages/treetime/src/mugration/__tests__/test_gm_mugration.rs)                                        | States and trait assignments of every node, confidence profiles within 1e-7; nodes named as v0 names them (ladderize, then `NODE_%07d` in preorder); seven standard cases and two zika cases with unknown traits (missing-data values, leaves without a metadata row) |
| Pipeline           | [`mugration/__tests__/test_run.rs`](../../packages/treetime/src/mugration/__tests__/test_run.rs)                                                          | Weight coverage, `pi`, pseudo-counts, refinement, sampling-bias scale, single-state rejection, leaf without metadata                      |
| Partition          | [`mugration/__tests__/test_discrete_marginal.rs`](../../packages/treetime/src/mugration/__tests__/test_discrete_marginal.rs)                              | Leaf observations and warnings, more than 128 named states, backward and forward passes, full run                                         |
| Transition counts  | [`discrete/__tests__/test_transition_counts.rs`](../../packages/treetime/src/partition/marginal/discrete/__tests__/test_transition_counts.rs)              | Discrete transition counts and node posteriors with 2, 3 and 5 states against a hand-enumerated F81 oracle; root filter                   |
| State posterior    | [`discrete/__tests__/test_state_posterior.rs`](../../packages/treetime/src/partition/marginal/discrete/__tests__/test_state_posterior.rs)                  | Most likely state, ties, entropy                                                                                                          |
| State alphabet     | [`alphabet/__tests__/test_state_alphabet.rs`](../../packages/treetime/src/alphabet/__tests__/test_state_alphabet.rs)                                      | Order, lookup, rejection of fewer than 2 states                                                                                           |
| Refinement         | [`gtr/__tests__/test_refinement.rs`](../../packages/treetime/src/gtr/__tests__/test_refinement.rs)                                                        | Keep and optimize rate policies, messages that each fit counts with, sampling-bias scale                                                  |
| Brent              | inline tests in [`gtr/brent_bracketed.rs`](../../packages/treetime/src/gtr/brent_bracketed.rs)                                                            | Pure math optimizer tests                                                                                                                 |

### Golden-master tolerance

The confidence profiles are compared with v0 at an absolute tolerance of 1e-7. Both implementations find the rate with a Brent search on $\sqrt{\mu}$ that stops at a relative step of $\sqrt{\epsilon} \approx 1.5 \times 10^{-8}$ (`BrentBracketed`, [packages/treetime/src/gtr/brent_bracketed.rs](../../packages/treetime/src/gtr/brent_bracketed.rs); scipy `brent` in v0). Near the optimum the likelihood is flat in $\mu$, so differences of the order of the machine precision in the cost move the stopping point within this band, and the confidences follow.

> [!IMPORTANT]
> **Investigation required.** Check these measurements on the golden-master datasets: v0 against itself, with only the Brent tolerance changed from the default to 1e-10, moves the confidences by up to 4.3e-8 (`zika_20_country_weights`); v1 against v0 differs by up to 2.5e-8; tightening the Brent tolerance of both to 1e-10 does not bring them closer (up to 1.9e-8). A tolerance below about 1e-7 tests the stopping point of the search, not the algorithm.

---

## Known Issues

- [kb/issues/M-mugration-refinement-counts-with-forward-messages-of-the-first-fit.md](../issues/M-mugration-refinement-counts-with-forward-messages-of-the-first-fit.md): later fits count with the forward messages of the first fitted model
- [kb/decisions/posterior-most-likely-state-tie-rule.md](../decisions/posterior-most-likely-state-tie-rule.md): the most likely state is the first state within 1e-10 of the maximum
- [kb/decisions/ambiguity-report-of-plausible-states.md](../decisions/ambiguity-report-of-plausible-states.md): the optional report of the states near the most likely state

---

## References

- <a id="ref-0"></a>Sagulenko, Pavel, Vadim Puller, and Richard A. Neher. 2018. "TreeTime: Maximum-Likelihood Phylodynamic Analysis." _Virus Evolution_ 4(1):vex042. https://doi.org/10.1093/ve/vex042
- <a id="ref-1"></a>Felsenstein, Joseph. 1981. "Evolutionary Trees from DNA Sequences: A Maximum Likelihood Approach." _Journal of Molecular Evolution_ 17(6):368-376. https://doi.org/10.1007/BF01734359 [↩](#cite-1)
- <a id="ref-2"></a>Felsenstein, Joseph. 2003. _Inferring Phylogenies._ Sinauer Associates. ISBN 978-0-87893-177-4. https://openlibrary.org/books/OL8127124M/Inferring_Phylogenies [↩](#cite-2)
- <a id="ref-3"></a>Ishikawa, Sohta A., Anna Zhukova, Wataru Iwasaki, and Olivier Gascuel. 2019. "A Fast Likelihood Method to Reconstruct and Visualize Ancestral Scenarios." _Molecular Biology and Evolution_ 36(9):2069-2085. https://doi.org/10.1093/molbev/msz131 [↩](#cite-3)
- <a id="ref-4"></a>Vaiente, Mara A., and Matthew Scotch. 2020. "Going Back to the Roots: Evaluating Bayesian Phylogeographic Models with Discrete Trait Uncertainty." _Infection, Genetics and Evolution_ 85:104501. https://doi.org/10.1016/j.meegid.2020.104501 [↩](#cite-4)
- <a id="ref-5"></a>Lemey, Philippe, Andrew Rambaut, Alexei J. Drummond, and Marc A. Suchard. 2009. "Bayesian Phylogeography Finds Its Roots." _PLoS Computational Biology_ 5(9):e1000520. https://doi.org/10.1371/journal.pcbi.1000520
- <a id="ref-6"></a>Edwards, Ceiridwen J., Marc A. Suchard, Philippe Lemey, et al. 2011. "Ancient Hybridization and an Irish Origin for the Modern Polar Bear Matriline." _Current Biology_ 21(15):1251-1258. https://doi.org/10.1016/j.cub.2011.05.058
