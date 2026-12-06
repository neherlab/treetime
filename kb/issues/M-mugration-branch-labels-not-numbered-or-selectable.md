# Mugration branch labels are not numbered and cannot be selected

`mugration` writes a branch label for every edge where the reconstructed trait changes, as `parent → child` (`fn trait_change()` in [packages/app-output/src/trait_annotations.rs](../../packages/app-output/src/trait_annotations.rs)), and the augur node data carries these labels for the changes and the root (`packages/app-output/src/augur_node_data_traits.rs`). The command has no option to choose which attributes get labels, what the labels are called, or a confidence threshold for them.

## Reference behavior

`augur traits` writes branch labels only for the columns named in `--branch-labels COLUMN[=NAME]`, can require a minimum confidence with `--branch-confidence`, and numbers repeated labels, so that three separate introductions read `South America → North America 1`, `2`, and `3` (`class BranchLabeller` in [augur/traits.py#L105-L170](https://github.com/nextstrain/augur/blob/78ecaeda1c166e1e937ef013d47467d579445237/augur/traits.py#L105-L170), options at [L185](https://github.com/nextstrain/augur/blob/78ecaeda1c166e1e937ef013d47467d579445237/augur/traits.py#L185)). Auspice selects a branch by its label, so labels that repeat cannot be told apart.

## Evidence

A TreeTime v1 pilot in the Nextstrain zika workflow (nightly `1.0.0-nightly.20261026T130313Z`) kept `augur traits` partly because of this difference; the zika build labels `region` changes with `--branch-labels region`.

## Fix direction

Add the label selection, the label name, and the confidence threshold to `mugration`, and number repeated labels in the order that augur uses.
