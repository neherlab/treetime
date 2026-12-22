# GTR Substitution Models

## Implemented Models

- [x] Named nucleotide models: JC69, K80, F81, HKY85, T92, TN93
- [x] Amino acid model: JTT92

## Model Inference

- [x] Model inference from data (sparse and dense paths)
- [x] Eigendecomposition (symmetric, caching)
- [x] expQt (matrix exponential for transition probabilities)
- [x] Equilibrium frequencies (pi vector, normalized)
- [x] Exchangeability matrix (W, symmetric, normalized by avg_transition)
- [x] Rate scaling (mu parameter)
- [x] Model document (`--output-model`): one JSON document `ModelOutput` with `branch_length_unit` (the unit of branch length in which `mu` and the indel rates apply; absent for trait models), `clock` (timetree: the clock rate of the run and whether the clock was relaxed), `alignments` (each file with its number, path, number of sites and indel rate; absent without alignments) and `models`, one entry per model, tagged `kind`. A `sequence` entry holds the partition number, the partition name, the alignment number, the number of sites, the site ranges, the state characters in the order of π and W, and the model fields W, π, μ and number of states; a `trait` entry (mugration) holds the attribute, the ordered state labels and the model fields. `shared_params` lists the share groups, each with the partition numbers of its members and its parameters. A run without any model reports the output as unavailable ([kb/decisions/model-document-reuse.md](../decisions/model-document-reuse.md))
- [x] One model per partition: `--model` and `--model-params` apply to every partition unless a partition rule sets its own `model` or `model_params` (a rule's `model_params` replaces the run's list)
- [x] Model check against the alphabet: `k80`, `hky85`, `t92` and `tn93` need `nuc`, `jtt92` needs `aa-no-stop`, `pi` needs one value per state ([kb/decisions/multi-alignment-partitions.md](../decisions/multi-alignment-partitions.md))
- [x] One relative rate μ per partition in optimize and timetree with several partitions, from the partition rules of the alignment items, or one per file (`--partition-rates estimate|equal`; rate step with W and π fixed, normalization to a site-weighted mean of 1: [kb/decisions/multi-alignment-partitions.md](../decisions/multi-alignment-partitions.md))
- [x] Shared model parameters across the `infer` partitions in share groups (`--shared-params none`, a list of parameters, or groups `{partitions, params}`; by default the `infer` partitions of one item with the same codon positions share W and π; joint fit of the shared W and π from the summed Fitch counts with one μ per partition: [kb/decisions/multi-alignment-partitions.md](../decisions/multi-alignment-partitions.md), section "Share groups")
- No rate variation across the sites of one partition: rate differences between sites come from partitions; `--gamma-categories` was removed ([kb/decisions/remove-discrete-gamma-rate-variation.md](../decisions/remove-discrete-gamma-rate-variation.md))

## Not Implemented

- [ ] Custom GTR from file (`--custom-gtr` / `GTR.from_file()` in v0): the v0 text format is not read; `ancestral --model-file` reads the JSON model document of v1 ([kb/algo/unimplemented.md](../algo/unimplemented.md#file-based-gtr-loading))
- [ ] Random GTR generation in the library (`GTR.random()` in v0); tests have their own generators ([kb/algo/unimplemented.md](../algo/unimplemented.md#random-gtr-generation))
- [ ] Site-specific models (multi-dimensional pi/W in v0): [kb/issues/M-gtr-site-specific-model-not-implemented.md](../issues/M-gtr-site-specific-model-not-implemented.md)

## In Another Place Than in v0

- Branch length optimization (v0 `optimal_t()`): the `optimize` module ([optimize.md](optimize.md))
- Sequence probability and state pairs (v0 `prob_t()`, `state_pair()`): the branch-length likelihood of the partitions, with eigenvalue-space coefficients per edge
- Model saved to a file (v0 `save_to_npz()`): the model document above

## References

- Jukes & Cantor (1969). "Evolution of Protein Molecules." In Munro (ed.), Mammalian Protein Metabolism, vol. 3, pp. 21-132. Academic Press
- Kimura (1980). "A simple method for estimating evolutionary rates of base substitutions through comparative studies of nucleotide sequences." J Mol Evol, 16(2):111-120. https://doi.org/10.1007/BF01731581
- Felsenstein (1981). "Evolutionary trees from DNA sequences: a maximum likelihood approach." J Mol Evol, 17(6):368-376. https://doi.org/10.1007/BF01734359
- Hasegawa, Kishino & Yano (1985). "Dating of the human-ape splitting by a molecular clock of mitochondrial DNA." J Mol Evol, 22(2):160-174. https://doi.org/10.1007/BF02101694
- Tamura (1992). "Estimation of the number of nucleotide substitutions when there are strong transition-transversion and G+C-content biases." Mol Biol Evol, 9(4):678-687. https://doi.org/10.1093/oxfordjournals.molbev.a040752
- Jones, Taylor & Thornton (1992). "The rapid generation of mutation data matrices from protein sequences." CABIOS, 8(3):275-282. https://doi.org/10.1093/bioinformatics/8.3.275
- Tamura & Nei (1993). "Estimation of the number of nucleotide substitutions in the control region of mitochondrial DNA in humans and chimpanzees." Mol Biol Evol, 10(3):512-526. https://doi.org/10.1093/oxfordjournals.molbev.a040023
