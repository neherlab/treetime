---
title: Command overview
description: How the TreeTime commands relate, and which inputs each one uses.
---

Many of TreeTime's commands define related workflows that contain each other partly.
The main difference between different workflows are whether they

- use sequence information (optional in some)
- use date information

`homoplasy` and `mugration` are thin wrappers around ancestral reconstruction.

## Tree building

`timetree`, `ancestral`, `homoplasy`, and `optimize` read their tree with `--tree`. With `--build-tree` they build it
from the sequences of `--alignment` instead, in the same process, and continue with that tree. `treetime build` builds
a tree and writes it, without a further analysis. `clock` and `mugration` take no alignment to build from: build the
tree with `treetime build` and give it with `--tree`.

```sh
treetime build --alignment aln.fasta --tree-builder native-parsimony --output-tree-nwk tree.nwk
treetime timetree --build-tree --alignment aln.fasta --tree-builder iqtree --metadata metadata.tsv --output-all out/
```

Several `--alignment` files are joined by sample name for the build; each file must hold the same samples. The built
tree passes through Newick and enters the command as an input tree would, so a run with `--build-tree` gives the same
result as `treetime build` followed by `--tree` with the same `--seed`. The built tree keeps the branch lengths of the
method: maximum-likelihood branch lengths for `cmaple`, `iqtree`, and `fasttree`, and for the native methods the number
of mutations on the branch divided by the alignment length. `treetime optimize --build-tree` gives the built tree
TreeTime's maximum-likelihood branch lengths. `--build-tree` keeps the root that the method returns, so it cannot be
combined with `--keep-root`, and it cannot be combined with `--tree`, `--segment-trees`, `--segment-alignments`, or
`--allow-missing-sequences`.

### Methods

Every tree build requires `--tree-builder` with one of these methods:

| Method             | Program                     | Presets                    |
| ------------------ | --------------------------- | -------------------------- |
| `native-parsimony` | TreeTime                    | `default`                  |
| `native-nj`        | TreeTime                    | `default`                  |
| `cmaple`           | CMAPLE, maximum likelihood  | `default`                  |
| `iqtree`           | IQ-TREE, maximum likelihood | `fast`, `thorough`, `full` |
| `fasttree`         | FastTree, approximately ML  | `default`                  |

- `native-parsimony` places the samples one by one at their most parsimonious position, then refines the tree by
  subtree pruning and regrafting
- `native-nj` builds a starting tree by neighbor joining on Jukes-Cantor distances, then refines it as
  `native-parsimony` does
- `iqtree` presets: `fast` is the default of `augur tree`, `thorough` the setting of the Nextstrain SARS-CoV-2 workflow,
  `full` the default of IQ-TREE

`cmaple`, `iqtree`, and `fasttree` are available when the build of TreeTime has the archives of these libraries;
`native-parsimony` and `native-nj` are always available.

### Choosing a method

TreeTime runs the named method on every alignment. Each method built nine datasets of the TreeTime repository with seed
1, and `timetree` dated each built tree; the table gives the relative error of the clock rate against the dated
reference tree of the dataset:

| Method             | Within 0.03 of the reference clock rate                     | Larger errors or failures                                                     |
| ------------------ | ----------------------------------------------------------- | ----------------------------------------------------------------------------- |
| `native-parsimony` | mpox, ebola, zika, RSV, flu, dengue, TB                     | SARS-CoV-2 (0.30), Lassa (1.84)                                               |
| `native-nj`        | mpox, ebola, zika, RSV, flu, dengue, TB                     | SARS-CoV-2 (0.12), Lassa (0.27)                                               |
| `cmaple`           | ebola, zika, flu                                            | RSV (0.043), SARS-CoV-2 (0.49), TB (0.24); fails on mpox; over 30 min on dengue and Lassa |
| `iqtree`           | ebola, zika, RSV, flu, dengue, Lassa, TB                    | SARS-CoV-2 (0.13, one seed in three gives a third of the rate); over 30 min on mpox |
| `fasttree`         | ebola, zika, flu, dengue, TB                                | RSV (0.12), Lassa (0.12); over 30 min on SARS-CoV-2                           |

The datasets range from 86 to 5,100 sequences and from 216 to 197,209 sites; several reference trees are IQ-TREE trees,
which favors `iqtree`. The root dates follow the clock rates, except on Lassa, where every method places the root 16
years or more from the reference date. The times are from 8 threads on one workstation.

### Parameters

`--tree-builder-params` takes a JSON or YAML map with one entry, named after the method of `--tree-builder`. The entry
holds an optional `preset` and the fields of the method; each field left out takes its value from the preset:

```sh
treetime build --alignment aln.fasta --tree-builder iqtree \
  --tree-builder-params '{"iqtree": {"preset": "thorough", "initial_trees": 20}}' --output-tree-nwk tree.nwk
```

| Method             | Fields                                                                                                         |
| ------------------ | -------------------------------------------------------------------------------------------------------------- |
| `native-parsimony` | `order`, `batch_size`, `spr_rounds`, `fitch_refresh`, `rebuild_radius`, `rebuild_max_leaves`, `rebuild_orders` |
| `native-nj`        | `top_hits_factor`, `spr_rounds`, `fitch_refresh`, `rebuild_radius`, `rebuild_max_leaves`, `rebuild_orders`     |
| `cmaple`           | `model`                                                                                                        |
| `iqtree`           | `model`, `initial_trees`, `stop`, `model_epsilon`, `polytomies`                                                |
| `fasttree`         | `model`, `rates`                                                                                               |

The `--help` text and the JSON schema of the config file (`treetime schema write`) describe each field with its range. An
entry for another method than the one of `--tree-builder` is an error. In a config file, the same map is the value of
`tree_builder_params`; a value on the command line replaces the map of the file.

The seed of `--seed` drives the build. With `native-parsimony`, `native-nj`, `cmaple`, and `fasttree`, the same input,
settings, seed, and number of `--jobs` give the same tree. `iqtree` can give another tree on a rerun.

### Outputs

`--output-inferred-tree-nwk <path>` writes the built tree in Newick format, with the branch lengths of the method, as soon
as the build ends, before the command changes it. `--output-all` writes it as `<command>.inferred.nwk`. The flag requires
`--build-tree`.

The node data of `timetree`, `ancestral`, and `optimize` (`--output-node-data`) holds a `tree_build` entry with the
method, its resolved parameters, the preset, the library version, the seed, and the number of threads. Every build also
logs the same record.

### From TreeTime 0.x

TreeTime 0.x built a tree with the first external program among IQ-TREE, FastTree, and RAxML that it found, whenever
`--tree` was missing. TreeTime 1 builds the tree only when asked, with `--build-tree` or `treetime build`, and without
an external program; a missing `--tree` without `--build-tree` is an error that names `--build-tree`.

## `build`

`treetime build` builds a tree from one or more alignments with the method of `--tree-builder` and writes it with the
tree outputs (`--output-tree-nwk`, `--output-all`). It keeps the root and the branch lengths that the method returns.

## `ancestral`

`ancestral` is a very fundamental workflow.
It requires sequence information and a tree and infers ancestral sequences for internal nodes on the tree and optionally
missing parts of sequence.

#### Inputs:

- ...

#### Steps:

- infer ancestral sequences
  - backward graph traversal, during which ...
  - calculate roots ...
  - forward graph traversal, during which ...

### Outputs:

- trees with internal nodes labeled
- inferred sequences

## `clock`

`clock` requires date information and does not require sequence information.
v0 needs sequence information with the flag `--covariation`, which runs a more complicated algorithm that tries to
estimate a clock model while accounting for shared ancestry of samples.
In practice, that algorithm has not been very useful, and v1 removed it: the regression is ordinary least squares.

#### Inputs:

- ...

#### Steps:

- (optional): run clock-filter to label/exclude tips that are outliers
- (v0 only, with `--covariation`): run a single iteration timetree analysis
- reroot the tree using `TreeTime.reroot`
- estimate clock model using `TreeTime.get_clock_model`

#### Outputs:

- rerooted tree
- table with dates and root-to-tip distances
- plot of root-to-tip distances vs time

## `timetree`

TreeTime 0.x runs this command when the command line names no subcommand.
It estimates a time tree and requires a tree (v0 can also infer the tree from an alignment).
It also requires either an alignment or the user to specify the sequence length.
This is needed for the probabilistic evolution models that determine how much a branch in the tree can be compressed and
stretched.
Much of the complexity of this workflow is hidden in the `TreeTime.run` function that goes through multiple iterations
of time tree estimation, rerooting, sequence inference, and so forth.
This complexity should be disentangled and made more explicit.

#### Inputs:

- ...

#### Steps

- `TreeTime.run` which under the hood does
  - initial iteration:
    - optimize the tree unless using the input branch length, otherwise infer ancestral sequences if an alignment is provided, remove unsupported branches.
    - (optional) reroot and clock filter. This is happening with the
    - `make_time_tree`: calculate branch length models either via inferring ancestral sequences (if sequences are provided) or using the branch length of the input tree and the sequence length
    - `make_time_tree`: infer initial time tree
  - subsequent iterations:
    - one initial reroot
    - optional step: coalescent models (most costly version only done in last iteration).
    - optional step: polytomy resolution
    - reinfer time tree and ancestral sequences
  - finally: evaluate rate variation and determine confidence intervals
- Happy path:
  - `infer_ancestral_sequences`
  - `reroot`
  - `make_time_tree`

#### Outputs:

- rerooted time tree
- plot of time tree
- table with dates and root-to-tip distances
- plot of root-to-tip distances vs time
- (optional): coalescent models
- molecular clock parameters

## `mugration`

This step is essentially a wrapper around `infer_ancestral_sequences` that pretends that traits like host species (pig,
chicken, etc) can be treated like sequence characters (A,C,G,T).
It assigns to each sample (tip in the tree) a sequence of length 1 with an alphabet that codes for the discrete traits.
These are often geographic locations and the name is a mash-up of "migration" and "mutation".

#### Inputs:

- ...

#### Steps

- coding of the discrete traits as one-character alphabet
- ancestral inference via the `reconstruct_discrete_traits` wrapper. This does some magic with GTR model inference that
  tries to counter sampling biases and basically inflates the rate at which characters change.

#### Outputs:

- ...

## `homoplasy`

Another wrapper around ancestral reconstruction.
It reconstructs ancestral sequences like `ancestral`, maps the mutations to the branches, and counts how often every
mutation and every site recurs across branches. It compares the number of mutations per site with a Poisson
distribution of the same mean to detect sites that are mutated suspiciously often.

#### Inputs:

- tree (`--tree`) and alignment (`--alignment`)
- the reconstruction flags of `ancestral` (`--method-anc`, `--model`, `--representation`, `--gap-fill`)
- `--const`: constant sites that the alignment leaves out
- `--rescale`: factor for the branch lengths of the tree
- `--drms`: table of drug resistance mutations that annotates the report

#### Steps:

- ancestral reconstruction and mapping of the mutations to branches
- sorting of the mutations into substitutions between determined states, changes involving ambiguous characters, and
  insertions and deletions
- multiplicity histograms, site hit histogram with the Poisson comparison, and ranked lists of recurrent mutations;
  with `--detailed`, also the terminal branches and the samples that carry recurrent mutations

#### Outputs:

- statistics JSON (`homoplasy.stats.json`) and text report (`homoplasy.report.txt`); the report is also logged at info
  level (`-v`)
- tree outputs with the branch mutations (`homoplasy.nwk`, `homoplasy.nexus`, and the other tree formats)
