# Mugration (Discrete Trait Reconstruction)

- [x] **Mugration command** (`treetime mugration`); algorithm: [kb/algo/mugration.md](../algo/mugration.md)

## Input Processing

- [x] Tree loading from `--tree`
- [x] Discrete state table from `--metadata`
- [x] Attribute column selection with `--attribute`
- [x] Custom taxon-name column with `--metadata-id-columns`
- [x] Auto-detect taxon-name column from `strain`, `name`, or `accession`, in this order (v0: `name`, `strain`, `accession`, then the first column; [kb/issues/M-mugration-column-detection-no-positional-fallback.md](../issues/M-mugration-column-detection-no-positional-fallback.md))
- [x] Weights file parsing and validation
- [x] Merge categories observed in states and weights files
- [x] Warn on categories missing from weights file
- [x] Enforce `--missing-weights-threshold`
- [x] Fill missing weights with mean observed weight
- [x] Normalize weights to sum to one
- [x] Build discrete state alphabet of names (sorted, no state limit) excluding missing-data token
- [x] Reject datasets with fewer than two states, the states of the weights file included ([kb/issues/M-mugration-single-state-trait-stops-unlike-augur.md](../issues/M-mugration-single-state-trait-stops-unlike-augur.md))
- [x] Treat tree leaves without a metadata row as missing data, with a warning per leaf and a count warning

## Reconstruction

- [x] GTR model construction (uniform rates, optional weight-based equilibrium frequencies)
- [x] Discrete marginal reconstruction (backward pass, forward pass)
- [x] Missing data handling (all-ones profile for tips with the missing-data value or without a metadata row)
- [x] Trait assignment from the most likely state of the posterior profiles, with the tie rule of [kb/decisions/posterior-most-likely-state-tie-rule.md](../decisions/posterior-most-likely-state-tie-rule.md)
- [x] Confidence profile and entropy per node (`StatePosterior`)

## Output

- [x] `mugration.traits.tsv` (`--output-traits`: per-node trait assignments, all nodes)
- [x] `mugration.nexus` (Nexus with the trait in BEAST comments; v0 `annotated_tree.nexus`)
- [x] `mugration.nwk` (Newick with the trait in comments with `--newick-annotations beast` or `nhx`, plain otherwise)
- [x] `mugration.model.json` (model document with one `trait` entry: attribute, ordered state labels, model parameters; v0 `GTR.txt`)
- [x] `mugration.node-data.json` (augur node data: traits, confidence, entropy, model, branch labels)

## Additional Features

- [x] Iterative GTR inference in the v0 order (golden masters: traits and confidences match v0 on nine cases)
- [x] Sampling bias correction (`--sampling-bias-correction`)
- [x] Table of the state probabilities of every node (`--confidence` or `--output-trait-probabilities`: `mugration.trait-probabilities.tsv`; v0 `confidence.csv`)
- [x] `--pc` pseudo-counts
- [x] Optional ambiguity report in the traits table, augur node data, and Auspice JSON (`--ambiguity-threshold`, `--ambiguity-outputs`; new in v1, [kb/decisions/ambiguity-report-of-plausible-states.md](../decisions/ambiguity-report-of-plausible-states.md))
- [x] Map of the trait values in the Auspice JSON (`--lat-longs`, augur's coordinates format; `meta.geo_resolutions` and the `map` panel, a run warning names the values without coordinates; new in v1)
