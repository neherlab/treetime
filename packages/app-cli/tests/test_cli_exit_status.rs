#[cfg(test)]
mod tests {
  use helpers::{ESC, Run, data_path, treetime, write_file};
  use itertools::Itertools;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use std::fs;
  use std::path::Path;
  use tempfile::tempdir;
  use treetime::build::method::available_methods;
  use treetime_utils::o;

  const BUILD_TREE_TIP: &str = "  tip: to build the tree from the alignment, add --build-tree";
  const RUN_FAILURE: &str = "Error: ";
  const BUILD_COMMAND_TIP: &str =
    "  tip: to build a tree from an alignment, run 'treetime build' and give its tree with --tree";

  #[test]
  fn test_cli_missing_input_is_a_plain_usage_error() {
    let run = treetime(&["ancestral"], &[]);
    assert_eq!(
      Run {
        code: Some(2),
        stdout: String::new(),
        stderr: "error: the following required arguments were not provided:\n  --tree <FILE>\n\n  tip: to build the tree from the alignment, add --build-tree\n".to_owned(),
      },
      run
    );
  }

  #[test]
  fn test_cli_argument_check_after_parsing_is_a_plain_usage_error() {
    let run = treetime(
      &[
        "timetree",
        "--tree",
        "tree.nwk",
        "--metadata",
        "metadata.tsv",
        "--branch-length-mode",
        "marginal",
      ],
      &[],
    );
    assert_eq!(
      Run {
        code: Some(2),
        stdout: String::new(),
        stderr: "error: --branch-length-mode=marginal requires an alignment: add --alignment or use \
                 --branch-length-mode=input\n"
          .to_owned(),
      },
      run
    );
  }

  #[test]
  fn test_cli_timetree_without_metadata_is_a_plain_usage_error() {
    let run = treetime(&["timetree", "--tree", "tree.nwk", "--sequence-length", "1000"], &[]);
    assert_eq!(
      Run {
        code: Some(2),
        stdout: String::new(),
        stderr: "error: the following required arguments were not provided:\n  --metadata <FILE>\n".to_owned(),
      },
      run
    );
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::hky85_aa(&["--alphabet", "aa", "--model", "hky85"], "the model hky85 needs the alphabet nuc because it sets rates between nucleotides, but the alphabet is aa")]
  #[case::jtt92_aa(&["--alphabet", "aa", "--model", "jtt92"], "the model jtt92 needs the alphabet aa-no-stop because its matrix holds the 20 amino acids without the stop '*', but the alphabet is aa")]
  #[trace]
  fn test_cli_timetree_without_alignment_checks_the_model_against_the_alphabet(
    #[case] model: &[&str],
    #[case] message: &str,
  ) {
    let dir = tempdir().unwrap();
    let (tree, metadata) = (data_path("zika/20/tree.nwk"), data_path("zika/20/metadata.tsv"));
    let output = dir.path().to_str().unwrap();
    let args = [
      &["timetree", "--tree", &tree, "--metadata", &metadata, "--sequence-length", "1000", "--output-all", output][..],
      model,
    ]
    .concat();
    assert_eq!(
      Run {
        code: Some(2),
        stdout: String::new(),
        stderr: format!("error: {message}\n"),
      },
      treetime(&args, &[])
    );
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::ancestral(&["ancestral", "--tree", "missing.nwk", "--alignment", "missing.fasta"])]
  #[case::clock(    &["clock",     "--tree", "missing.nwk", "--metadata", "missing.tsv"])]
  #[case::homoplasy(&["homoplasy", "--tree", "missing.nwk", "--alignment", "missing.fasta"])]
  #[case::mugration(&["mugration", "--tree", "missing.nwk", "--metadata", "missing.tsv", "--attribute", "country"])]
  #[case::optimize( &["optimize",  "--tree", "missing.nwk", "--alignment", "missing.fasta"])]
  #[case::prune(    &["prune",     "--tree", "missing.nwk"])]
  #[case::timetree( &["timetree",  "--tree", "missing.nwk", "--metadata", "missing.tsv", "--alignment", "missing.fasta"])]
  #[trace]
  fn test_cli_run_without_outputs_fails_before_reading_inputs(#[case] args: &[&str]) {
    let run = treetime(args, &[]);
    assert_eq!(
      Run {
        code: Some(2),
        stdout: String::new(),
        stderr: "error: No outputs selected: add -O <DIR> to write the default outputs into a folder, or a per-file \
                 --output-* flag\n"
          .to_owned(),
      },
      run
    );
  }

  #[test]
  fn test_cli_output_selection_without_output_folder_is_a_plain_usage_error() {
    let dir = tempdir().unwrap();
    let config = write_file(dir.path(), "config.yaml", "output_selection: [nwk]\n");
    let run = treetime(
      &[
        "clock",
        "--config",
        &config,
        "--tree",
        &data_path("zika/20/tree.nwk"),
        "--metadata",
        &data_path("zika/20/metadata.tsv"),
        "--output-tree-nexus",
        dir.path().join("tree.nexus").to_str().unwrap(),
      ],
      &[],
    );
    assert_eq!(
      Run {
        code: Some(2),
        stdout: String::new(),
        stderr: "error: --output-selection requires --output-all\n".to_owned(),
      },
      run
    );
  }

  #[test]
  fn test_cli_output_selection_takes_the_output_folder_from_the_config_file() {
    let dir = tempdir().unwrap();
    let output = dir.path().join("out");
    let config = write_file(
      dir.path(),
      "config.yaml",
      &format!("output_all: {}\n", output.to_str().unwrap()),
    );
    let run = treetime(
      &[
        "clock",
        "--config",
        &config,
        "--tree",
        &data_path("zika/20/tree.nwk"),
        "--metadata",
        &data_path("zika/20/metadata.tsv"),
        "--output-selection",
        "nwk",
      ],
      &[],
    );
    assert_eq!((Some(0), ""), (run.code, run.stderr.as_str()));
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::conflict(    "clock", "keep_root: true\nreroot: oldest\n",   "error: invalid configuration: `keep_root` cannot be used together with `reroot`")]
  #[case::unknown_key( "clock", "definitely_not_a_real_field: 1\n",   "error: invalid configuration: unknown field `definitely_not_a_real_field`")]
  #[trace]
  fn test_cli_invalid_config_file_is_a_usage_error(#[case] command: &str, #[case] text: &str, #[case] first_line: &str) {
    let dir = tempdir().unwrap();
    let config = write_file(dir.path(), "config.yaml", text);
    let run = treetime(&[command, "--config", &config], &[]);
    assert_eq!(
      (Some(2), first_line, false, false),
      (
        run.code,
        run.stderr.lines().next().unwrap_or_default(),
        run.stderr.contains(ESC),
        run.stderr.contains("Location:")
      )
    );
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::command(  "timetree", "coalescent: 1e999y\n",                                      "coalescent: ")]
  #[case::pipeline( "pipeline", "steps:\n  - name: tt\n    timetree:\n      coalescent: 1e999y\n", "steps.0.timetree.coalescent: ")]
  #[trace]
  fn test_cli_config_value_that_passes_the_schema_and_fails_conversion_is_a_usage_error(
    #[case] command: &str,
    #[case] text: &str,
    #[case] context: &str,
  ) {
    let dir = tempdir().unwrap();
    let config = write_file(dir.path(), "config.yaml", text);
    let run = treetime(&[command, "--config", &config], &[]);
    let first_line = format!(
      "error: invalid configuration: {context}invalid value: '1e999y' is not a coalescent prior. Give a fixed time \
       scale as a positive number in substitutions per site (0.01, 1e-2) or as a positive number directly followed by \
       the time unit y, w or d (10y, 26w, 90d); opt to fit a constant time scale; or skyline to fit a \
       piecewise-constant one"
    );
    assert_eq!(
      (Some(2), first_line.as_str(), false),
      (
        run.code,
        run.stderr.lines().next().unwrap_or_default(),
        run.stderr.contains("Location:")
      )
    );
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::out_of_range(        &["--tree-builder", "native-parsimony", "--tree-builder-params", "{native-parsimony: {batch_size: 0}}"],    "",                                                                                          (Some(2), "error: invalid value '{native-parsimony: {batch_size: 0}}' for '--tree-builder-params <MAP>': tree_builder_params.native-parsimony.batch_size: 0 is less than the minimum of 1"))]
  #[case::wrong_type(          &["--tree-builder", "native-parsimony", "--tree-builder-params", "{native-parsimony: {batch_size: x}}"],    "",                                                                                          (Some(2), "error: invalid value '{native-parsimony: {batch_size: x}}' for '--tree-builder-params <MAP>': tree_builder_params.native-parsimony.batch_size: \"x\" is not of type \"integer\""))]
  #[case::null_value(          &["--tree-builder", "native-parsimony", "--tree-builder-params", "{native-parsimony: {batch_size: null}}"], "",                                                                                          (Some(2), "error: invalid value '{native-parsimony: {batch_size: null}}' for '--tree-builder-params <MAP>': tree_builder_params.native-parsimony.batch_size: null is not of type \"integer\""))]
  #[case::unknown_key(         &["--tree-builder", "native-parsimony", "--tree-builder-params", "{native-parsimony: {batch: 1}}"],         "",                                                                                          (Some(2), "error: invalid value '{native-parsimony: {batch: 1}}' for '--tree-builder-params <MAP>': tree_builder_params.native-parsimony: unknown field `batch`"))]
  #[case::variant_unknown_key( &["--tree-builder", "iqtree", "--tree-builder-params", "{iqtree: {stop: {kind: fixed, iterations: 2, typo: 1}}}"], "",                                                                                    (Some(2), "error: invalid value '{iqtree: {stop: {kind: fixed, iterations: 2, typo: 1}}}' for '--tree-builder-params <MAP>': tree_builder_params.iqtree.stop: unknown field `typo`"))]
  #[case::raxml_ng_out_of_range(&["--tree-builder", "raxml-ng", "--tree-builder-params", "{raxml-ng: {difficulty_trees: 1}}"], "",                                                                                                    (Some(2), "error: invalid value '{raxml-ng: {difficulty_trees: 1}}' for '--tree-builder-params <MAP>': tree_builder_params.raxml-ng.difficulty_trees: 1 is less than the minimum of 2"))]
  #[case::raxml8_out_of_range(  &["--tree-builder", "raxml8", "--tree-builder-params", "{raxml8: {model_epsilon: 0}}"], "",                                                                                                           (Some(2), "error: invalid value '{raxml8: {model_epsilon: 0}}' for '--tree-builder-params <MAP>': tree_builder_params.raxml8.model_epsilon: 0 is less than the minimum of 1e-6"))]
  #[case::veryfasttree_range(   &["--tree-builder", "veryfasttree", "--tree-builder-params", "{veryfasttree: {threads_level: 5}}"], "",                                                                                               (Some(2), "error: invalid value '{veryfasttree: {threads_level: 5}}' for '--tree-builder-params <MAP>': tree_builder_params.veryfasttree.threads_level: 5 is greater than the maximum of 4"))]
  #[case::raxml_ng_other_method(&["--tree-builder", "raxml8", "--tree-builder-params", "{raxml-ng: {}}"], "",                                                                                                                         (Some(2), "error: tree_builder_params.raxml-ng sets parameters of the method raxml-ng, but --tree-builder is raxml8: remove the entry raxml-ng, or build with --tree-builder raxml-ng"))]
  #[case::other_method(        &["--tree-builder", "native-nj", "--tree-builder-params", "{native-parsimony: {}}"],                      "",                                                                                          (Some(2), "error: tree_builder_params.native-parsimony sets parameters of the method native-parsimony, but --tree-builder is native-nj: remove the entry native-parsimony, or build with --tree-builder native-parsimony"))]
  #[case::params_without_method(&["--tree-builder-params", "{native-nj: {}}"],                                                            "",                                                                                          (Some(2), "error: invalid arguments: --tree-builder-params: `tree_builder_params` requires `tree_builder`"))]
  #[case::config_out_of_range( &[],                                                                                                      "tree_builder: native-parsimony\ntree_builder_params: {native-parsimony: {batch_size: 0}}\n",   (Some(2), "error: invalid configuration: tree_builder_params.native-parsimony.batch_size: 0 is less than the minimum of 1"))]
  #[case::config_wrong_type(   &[],                                                                                                      "tree_builder: native-parsimony\ntree_builder_params: {native-parsimony: {batch_size: x}}\n",   (Some(2), "error: invalid configuration: tree_builder_params.native-parsimony.batch_size: \"x\" is not of type \"integer\""))]
  #[case::config_null_value(   &[],                                                                                                      "tree_builder: native-parsimony\ntree_builder_params: {native-parsimony: {batch_size: null}}\n", (Some(2), "error: invalid configuration: tree_builder_params.native-parsimony.batch_size: null is not of type \"integer\""))]
  #[case::config_unknown_key(  &[],                                                                                                      "tree_builder: native-parsimony\ntree_builder_params: {native-parsimony: {batch: 1}}\n",        (Some(2), "error: invalid configuration: tree_builder_params.native-parsimony: unknown field `batch`"))]
  #[case::config_other_method( &[],                                                                                                      "tree_builder: native-nj\ntree_builder_params: {native-parsimony: {}}\n",                      (Some(2), "error: tree_builder_params.native-parsimony sets parameters of the method native-parsimony, but --tree-builder is native-nj: remove the entry native-parsimony, or build with --tree-builder native-parsimony"))]
  #[case::config_params(       &[],                                                                                                      "tree_builder_params: {native-nj: {}}\n",                                                       (Some(2), "error: invalid configuration: `tree_builder_params` requires `tree_builder`"))]
  #[case::config_and_flag(     &["--tree-builder-params", "{native-parsimony: {}}"],                                                    "tree_builder: native-nj\n",                                                                    (Some(2), "error: tree_builder_params.native-parsimony sets parameters of the method native-parsimony, but --tree-builder is native-nj: remove the entry native-parsimony, or build with --tree-builder native-parsimony"))]
  #[case::flag_out_of_range_over_config(&["--tree-builder-params", "{native-parsimony: {batch_size: 0}}"],                               "tree_builder: native-parsimony\ntree_builder_params: {native-parsimony: {batch_size: 5}}\n",   (Some(2), "error: invalid value '{native-parsimony: {batch_size: 0}}' for '--tree-builder-params <MAP>': tree_builder_params.native-parsimony.batch_size: 0 is less than the minimum of 1"))]
  #[trace]
  fn test_cli_build_rejects_invalid_tree_builder_settings_before_reading_inputs(
    #[case] flags: &[&str],
    #[case] config: &str,
    #[case] expected: (Option<i32>, &str),
  ) {
    let dir = tempdir().unwrap();
    let output = dir.path().join("tree.nwk");
    let config_args = if config.is_empty() {
      vec![]
    } else {
      vec![o!("--config"), write_file(dir.path(), "config.yaml", config)]
    };
    let args = [
      vec![o!("build"), o!("--alignment"), o!("missing.fasta"), o!("--output-tree-nwk"), output.to_str().unwrap().to_owned()],
      config_args,
      flags.iter().map(|flag| (*flag).to_owned()).collect(),
    ]
    .concat();
    let run = treetime(&args.iter().map(String::as_str).collect::<Vec<_>>(), &[]);
    assert_eq!(expected, (run.code, run.stderr.lines().next().unwrap_or_default()));
  }

  #[test]
  fn test_cli_build_without_a_method_names_the_available_methods() {
    let dir = tempdir().unwrap();
    let output = dir.path().join("tree.nwk");
    let run = treetime(
      &[
        "build",
        "--alignment",
        "missing.fasta",
        "--output-tree-nwk",
        output.to_str().unwrap(),
      ],
      &[],
    );
    let expected = format!(
      "error: building a tree requires a method: add --tree-builder <method> with one of the methods of this build of \
       TreeTime: {}",
      available_methods().iter().join(", ")
    );
    assert_eq!(
      (Some(2), expected.as_str()),
      (run.code, run.stderr.lines().next().unwrap_or_default())
    );
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::keep_root(                  &["timetree", "--build-tree", "--alignment", "a.fasta", "--metadata", "m.tsv", "--keep-root"],                      "",                                    (Some(2), "error: the argument '--build-tree' cannot be used with '--keep-root'"))]
  #[case::tree(                       &["timetree", "--build-tree", "--alignment", "a.fasta", "--metadata", "m.tsv", "--tree", "t.nwk"],                  "",                                    (Some(2), "error: the argument '--build-tree' cannot be used with '--tree <FILE>'"))]
  #[case::segment_trees(              &["optimize", "--build-tree", "--alignment", "a.fasta", "--segment-trees", "t.nwk"],                                "",                                    (Some(2), "error: the argument '--build-tree' cannot be used with '--segment-trees <FILE>...'"))]
  #[case::segment_alignments(         &["ancestral", "--build-tree", "--alignment", "a.fasta", "--segment-alignments", "b.fasta"],                        "",                                    (Some(2), "error: the argument '--build-tree' cannot be used with '--segment-alignments <FILE>'"))]
  #[case::without_alignment(          &["homoplasy", "--build-tree"],                                                                                     "",                                    (Some(2), "error: invalid arguments: --build-tree: `build_tree` requires `alignment`"))]
  #[case::allow_missing_sequences(    &["homoplasy", "--build-tree", "--alignment", "a.fasta", "--allow-missing-sequences"],                              "",                                    (Some(2), "error: the argument '--build-tree' cannot be used with '--allow-missing-sequences'"))]
  #[case::tree_builder_without_build( &["ancestral", "--tree", "t.nwk", "--alignment", "a.fasta", "--tree-builder", "native-nj"],                         "",                                    (Some(2), "error: invalid arguments: --tree-builder: `tree_builder` requires `build_tree`"))]
  #[case::params_without_build(       &["optimize", "--tree", "t.nwk", "--alignment", "a.fasta", "--tree-builder-params", "{native-nj: {}}"],             "",                                    (Some(2), "error: invalid arguments: --tree-builder-params: `tree_builder_params` requires `tree_builder`; --tree-builder-params: `tree_builder_params` requires `build_tree`"))]
  #[case::optimize_seed_without_build(&["optimize", "--tree", "t.nwk", "--alignment", "a.fasta", "--seed", "1"],                                          "",                                    (Some(2), "error: invalid arguments: --seed: `seed` requires `build_tree`"))]
  #[case::inferred_tree_without_build(&["ancestral", "--tree", "t.nwk", "--alignment", "a.fasta", "--output-inferred-tree-nwk", "t2.nwk"],                 "",                                    (Some(2), "error: --output-inferred-tree-nwk was requested, but a run without --build-tree builds no tree"))]
  #[case::config_inferred_tree_without_build(&["optimize", "--tree", "t.nwk", "--alignment", "a.fasta"],                                               "output_inferred_tree_nwk: t2.nwk\n",  (Some(2), "error: --output-inferred-tree-nwk was requested, but a run without --build-tree builds no tree"))]
  #[case::config_tree(                &["timetree", "--alignment", "a.fasta", "--metadata", "m.tsv", "--build-tree"],                                     "tree: t.nwk\n",                       (Some(2), "error: invalid configuration: `build_tree` cannot be used together with `tree`"))]
  #[case::config_keep_root(           &["timetree", "--alignment", "a.fasta", "--metadata", "m.tsv"],                                                     "build_tree: true\nkeep_root: true\n", (Some(2), "error: invalid configuration: `build_tree` cannot be used together with `keep_root`"))]
  #[case::config_without_alignment(   &["ancestral"],                                                                                                     "build_tree: true\n",                  (Some(2), "error: invalid configuration: `build_tree` requires `alignment`"))]
  #[case::config_tree_builder(        &["timetree", "--tree", "t.nwk", "--alignment", "a.fasta", "--metadata", "m.tsv"],                                  "tree_builder: native-nj\n",           (Some(2), "error: invalid configuration: `tree_builder` requires `build_tree`"))]
  #[case::config_optimize_seed(       &["optimize", "--tree", "t.nwk", "--alignment", "a.fasta"],                                                         "seed: 1\n",                           (Some(2), "error: invalid configuration: `seed` requires `build_tree`"))]
  #[case::build_in_config_builder_on_flag(&["timetree", "--alignment", "a.fasta", "--metadata", "m.tsv", "--tree-builder", "native-nj"],                  "build_tree: true\n",                  (Some(1), RUN_FAILURE))]
  #[case::alignment_in_config_build_on_flag(&["ancestral", "--build-tree", "--tree-builder", "native-nj"],                                                "alignment: [a.fasta]\n",              (Some(1), RUN_FAILURE))]
  #[case::build_in_config_seed_on_flag(&["optimize", "--alignment", "a.fasta", "--seed", "1", "--tree-builder", "native-nj"],                            "build_tree: true\n",                  (Some(1), RUN_FAILURE))]
  #[case::largest_seed_on_flag(       &["optimize", "--alignment", "a.fasta", "--seed", "9007199254740991", "--tree-builder", "native-nj"],             "build_tree: true\n",                  (Some(1), RUN_FAILURE))]
  #[case::seed_above_range_on_flag(   &["optimize", "--alignment", "a.fasta", "--seed", "9007199254740992", "--tree-builder", "native-nj"],             "build_tree: true\n",                  (Some(2), "error: invalid value '9007199254740992' for '--seed <SEED>': 9007199254740992 is not in 0..=9007199254740991"))]
  #[case::largest_seed_in_config(     &["optimize", "--alignment", "a.fasta", "--tree-builder", "native-nj"],                                             "build_tree: true\nseed: 9007199254740991\n", (Some(1), RUN_FAILURE))]
  #[case::seed_above_range_in_config( &["optimize", "--alignment", "a.fasta", "--tree-builder", "native-nj"],                                             "build_tree: true\nseed: 9007199254740992\n", (Some(2), "error: invalid configuration: seed: 9007199254740992 is greater than the maximum of 9007199254740991"))]
  #[trace]
  fn test_cli_build_tree_argument_rules_are_usage_errors(
    #[case] args: &[&str],
    #[case] config: &str,
    #[case] expected: (Option<i32>, &str),
  ) {
    let dir = tempdir().unwrap();
    let config_args = if config.is_empty() {
      vec![]
    } else {
      vec![o!("--config"), write_file(dir.path(), "config.yaml", config)]
    };
    let output = dir.path().join("out");
    let args = [
      args.iter().map(|arg| (*arg).to_owned()).collect(),
      vec![o!("--output-all"), output.to_str().unwrap().to_owned()],
      config_args,
    ]
    .concat();
    let run = treetime(&args.iter().map(String::as_str).collect::<Vec<_>>(), &[]);
    assert_eq!(expected, (run.code, run.stderr.lines().next().unwrap_or_default()));
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::timetree( &["timetree", "--alignment", "a.fasta", "--metadata", "m.tsv"], "  --tree <FILE>", BUILD_TREE_TIP)]
  #[case::ancestral(&["ancestral", "--alignment", "a.fasta"],                        "  --tree <FILE>", BUILD_TREE_TIP)]
  #[case::homoplasy(&["homoplasy", "--alignment", "a.fasta"],                        "  --tree <FILE>", BUILD_TREE_TIP)]
  #[case::optimize( &["optimize", "--alignment", "a.fasta"],                         "  --tree <FILE>", BUILD_TREE_TIP)]
  #[case::v0_form(  &["--aln", "a.fasta", "--dates", "m.tsv"],                       "  --tree <FILE>", BUILD_TREE_TIP)]
  #[case::clock(    &["clock", "--metadata", "m.tsv"],                               "  --tree <FILE>", BUILD_COMMAND_TIP)]
  #[case::v0_clock( &["clock", "--aln", "a.fasta", "--dates", "m.tsv"],              "  --tree <FILE>", BUILD_COMMAND_TIP)]
  #[trace]
  fn test_cli_missing_tree_names_the_way_to_build_one(#[case] args: &[&str], #[case] missing: &str, #[case] tip: &str) {
    let dir = tempdir().unwrap();
    let output = dir.path().join("out");
    let run = treetime(&[args, &["--output-all", output.to_str().unwrap()]].concat(), &[]);
    let error = run.stderr.lines().skip_while(|line| !line.starts_with("error:")).collect::<Vec<_>>();
    assert_eq!(
      (Some(2), vec!["error: the following required arguments were not provided:", missing, "", tip]),
      (run.code, error)
    );
  }

  #[test]
  fn test_cli_run_without_outputs_fails_before_reading_a_malformed_input() {
    let dir = tempdir().unwrap();
    let tree = write_file(dir.path(), "tree.nwk", "this is not a Newick tree");
    let run = treetime(&["prune", "--tree", &tree], &[]);
    assert_eq!(
      Run {
        code: Some(2),
        stdout: String::new(),
        stderr: "error: No outputs selected: add -O <DIR> to write the default outputs into a folder, or a per-file \
                 --output-* flag\n"
          .to_owned(),
      },
      run
    );
  }

  #[test]
  fn test_cli_run_that_would_overwrite_its_input_fails_before_writing() {
    let dir = tempdir().unwrap();
    let tree = write_file(dir.path(), "tree.nwk", "(A:0.1,B:0.2)root;\n");
    let run = treetime(&["prune", "--tree", &tree, "--output-tree-nwk", &tree], &[]);
    assert_eq!(
      (
        Run {
          code: Some(2),
          stdout: String::new(),
          stderr: format!(
            "error: --tree '{tree}' names the same file as the output --output-tree-nwk '{tree}': the run would \
             overwrite its own input\n"
          ),
        },
        o!("(A:0.1,B:0.2)root;\n")
      ),
      (run, fs::read_to_string(&tree).unwrap())
    );
  }

  #[test]
  fn test_cli_translation_template_that_matches_an_output_fails_before_writing() {
    let dir = tempdir().unwrap();
    let tree = write_file(dir.path(), "tree.nwk", "(A:0.1,B:0.2)root;\n");
    let alignment = write_file(dir.path(), "aln.fasta", ">A\nACGT\n>B\nACGA\n");
    let template = dir.path().join("aa/{cds}.fasta").to_str().unwrap().to_owned();
    let output = dir.path().join("aa/S.fasta").to_str().unwrap().to_owned();
    let run = treetime(
      &[
        "ancestral",
        "--tree",
        &tree,
        "--alignment",
        &alignment,
        "--translations",
        &template,
        "--cds-selection",
        "S",
        "--output-sequences",
        &output,
      ],
      &[],
    );
    assert_eq!(
      (
        Run {
          code: Some(2),
          stdout: String::new(),
          stderr: format!(
            "error: --translations '{output}' names the same file as the output --output-sequences '{output}': the run \
             would overwrite its own input\n"
          ),
        },
        false
      ),
      (run, Path::new(&output).exists())
    );
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::other_names(   &["G"],                        (0, ""),                                                                                                                                                                                     &["G.fasta", "G_withInternalNodes.fasta"], true)]
  #[case::suffixed_name( &["X", "X_withInternalNodes"], (2, "error: --translations 'TR/X_withInternalNodes.fasta' names the same file as the output --output-translations 'TR/X_withInternalNodes.fasta': the run would overwrite its own input\n"), &["X.fasta", "X_withInternalNodes.fasta"], false)]
  #[trace]
  fn test_cli_augur_translation_templates_in_one_folder_collide_only_by_cds_names(
    #[case] cdses: &[&str],
    #[case] (code, stderr): (i32, &str),
    #[case] files: &[&str],
    #[case] node_data_written: bool,
  ) {
    let dir = tempdir().unwrap();
    let tree = write_file(dir.path(), "tree.nwk", "((A:0.1,B:0.2):0.05,C:0.3);\n");
    let alignment = write_file(dir.path(), "aln.fasta", ">A\nATGAAATAA\n>B\nATGAAGTAA\n>C\nATGCAATAA\n");
    let gff = cdses
      .iter()
      .map(|cds| format!("ref\t.\tCDS\t1\t9\t.\t+\t0\tName={cds};gene={cds}\n"))
      .collect::<Vec<_>>()
      .concat();
    let annotation = write_file(dir.path(), "genome.gff3", &format!("##gff-version 3\n{gff}"));
    let translations = dir.path().join("tr");
    fs::create_dir_all(&translations).unwrap();
    let translation = ">A\nMK*\n>B\nMK*\n>C\nMQ*\n";
    for cds in cdses {
      write_file(&translations, &format!("{cds}.fasta"), translation);
    }
    let last_input = translations.join(format!("{}.fasta", cdses[cdses.len() - 1]));
    let node_data = dir.path().join("out.json");
    let tr = translations.to_str().unwrap();
    let run = treetime(
      &[
        "ancestral",
        "--tree",
        &tree,
        "--alignment",
        &format!("{{path: '{alignment}', annotation: '{annotation}'}}"),
        "--translations",
        &format!("{tr}/%GENE.fasta"),
        "--output-translations",
        &format!("{tr}/%GENE_withInternalNodes.fasta"),
        "--output-node-data",
        node_data.to_str().unwrap(),
      ],
      &[],
    );
    let mut written = fs::read_dir(&translations)
      .unwrap()
      .map(|entry| entry.unwrap().file_name().into_string().unwrap())
      .collect::<Vec<_>>();
    written.sort();
    assert_eq!(
      (
        (Some(code), stderr.replace("TR", tr)),
        files.iter().map(|file| (*file).to_owned()).collect::<Vec<_>>(),
        node_data_written,
        translation.to_owned(),
      ),
      (
        (run.code, run.stderr),
        written,
        node_data.exists(),
        fs::read_to_string(last_input).unwrap(),
      )
    );
  }

  #[test]
  fn test_cli_homoplasy_without_alignment_fails_before_reading_the_drms() {
    let dir = tempdir().unwrap();
    let tree = write_file(dir.path(), "tree.nwk", "(A:0.1,B:0.2)root;\n");
    let drms = dir.path().join("missing.tsv");
    let out = dir.path().join("out");
    let run = treetime(
      &[
        "homoplasy",
        "--tree",
        &tree,
        "--drms",
        drms.to_str().unwrap(),
        "-O",
        out.to_str().unwrap(),
      ],
      &[],
    );
    assert_eq!(
      Run {
        code: Some(2),
        stdout: String::new(),
        stderr: "error: --alignment is required: pass one or more FASTA files, or '-' to read standard input\n"
          .to_owned(),
      },
      run
    );
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::generated_output_overwrites_input(
    "output_all: out\nsteps:\n  - name: anc\n    ancestral:\n      alignment: [a.fasta]\n      tree: out/anc/ancestral.nwk\n",
    "error: in pipeline step `anc`: --tree 'DIR/out/anc/ancestral.nwk' names the same file as the output --output-all \
     'DIR/out/anc/ancestral.nwk': the run would overwrite its own input\n"
  )]
  #[case::step_without_outputs(
    "steps:\n  - name: anc\n    ancestral:\n      alignment: [a.fasta]\n      tree: out/anc/ancestral.nwk\n",
    "error: in pipeline step `anc`: the step writes no outputs; set the top-level `output_all` key of the pipeline, \
     pass `treetime pipeline --output-all <dir>`, or name output files in the step\n"
  )]
  #[trace]
  fn test_cli_pipeline_step_output_error_is_a_usage_error(#[case] pipeline: &str, #[case] expected_stderr: &str) {
    let dir = tempdir().unwrap();
    fs::create_dir_all(dir.path().join("out/anc")).unwrap();
    let tree = write_file(&dir.path().join("out/anc"), "ancestral.nwk", "(A:0.1,B:0.2)root;\n");
    let config = write_file(dir.path(), "pipeline.yaml", pipeline);
    let run = treetime(&["pipeline", "--config", &config], &[]);
    assert_eq!(
      (
        Run {
          code: Some(2),
          stdout: String::new(),
          stderr: expected_stderr.replace("DIR", dir.path().to_str().unwrap()),
        },
        o!("(A:0.1,B:0.2)root;\n")
      ),
      (run, fs::read_to_string(&tree).unwrap())
    );
  }

  #[test]
  fn test_cli_standard_input_for_two_inputs_is_a_usage_error() {
    let dir = tempdir().unwrap();
    let output = dir.path().join("out.nwk");
    let run = treetime(
      &[
        "prune",
        "--tree",
        "-",
        "--remove-file",
        "-",
        "--output-tree-nwk",
        output.to_str().unwrap(),
      ],
      &[],
    );
    assert_eq!(
      Run {
        code: Some(2),
        stdout: String::new(),
        stderr: "error: Standard input can be read only once, but --tree and --remove-file read it\n".to_owned(),
      },
      run
    );
  }

  #[test]
  fn test_cli_failed_run_exits_with_one_and_shows_no_source_location() {
    let run = treetime(
      &[
        "clock",
        "--tree",
        "missing/tree.nwk",
        "--metadata",
        "missing/metadata.tsv",
        "--output-tree-nwk",
        "missing/tree.out.nwk",
      ],
      &[],
    );
    assert_eq!(
      (Some(1), true, false, false, false),
      (
        run.code,
        run.stderr.starts_with("Error:"),
        run.stderr.contains(ESC),
        run.stderr.contains("Location:"),
        run.stderr.contains("RUST_BACKTRACE")
      )
    );
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::usage_never(     &["ancestral", "--color=never"],                          &[],                (Some(2), false))]
  #[case::usage_always(    &["ancestral", "--color=always"],                         &[],                (Some(2), true))]
  #[case::usage_auto_pipe( &["ancestral"],                                           &[],                (Some(2), false))]
  #[case::no_color_always( &["ancestral", "--color", "always"],                      &[("NO_COLOR", "1")], (Some(2), true))]
  #[case::clap_never(      &["ancestral", "--no-such-flag", "--color=never"],        &[],                (Some(2), false))]
  #[case::clap_always(     &["--color=always", "ancestral", "--no-such-flag"],       &[],                (Some(2), true))]
  #[case::failure_never(   &["clock", "--tree=x.nwk", "--metadata=x.tsv", "--output-tree-nwk=x/out.nwk", "--color=never"],  &[], (Some(1), false))]
  #[case::failure_always(  &["clock", "--tree=x.nwk", "--metadata=x.tsv", "--output-tree-nwk=x/out.nwk", "--color=always"], &[], (Some(1), true))]
  #[trace]
  fn test_cli_color_flag_controls_error_colors(
    #[case] args: &[&str],
    #[case] env: &[(&str, &str)],
    #[case] expected: (Option<i32>, bool),
  ) {
    let run = treetime(args, env);
    assert_eq!(expected, (run.code, run.stderr.contains(ESC)));
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::never(  "never",  false)]
  #[case::always( "always", true)]
  #[trace]
  fn test_cli_color_flag_controls_log_colors(#[case] color: &str, #[case] expected_colors: bool) {
    let dir = tempdir().unwrap();
    let out = dir.path().join("out");
    let run = treetime(
      &[
        "clock",
        "--tree",
        &data_path("zika/20/tree.nwk"),
        "--metadata",
        &data_path("zika/20/metadata.tsv"),
        "--output-all",
        out.to_str().unwrap(),
        "--verbose",
        "--no-progress",
        "--color",
        color,
      ],
      &[],
    );
    assert_eq!(
      (Some(0), true, expected_colors),
      (run.code, run.stderr.contains("# Command line arguments"), run.stderr.contains(ESC))
    );
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::analysis_command( &["clock", "--jobs", "1", "--help"],  Some(0))]
  #[case::pipeline(         &["pipeline", "-j", "1", "--help"],   Some(0))]
  #[case::before_command(   &["--jobs", "1", "clock", "--help"],  Some(2))]
  #[case::tool_command(     &["completions", "bash", "-j", "1"],  Some(2))]
  #[trace]
  fn test_cli_jobs_flag_belongs_to_the_run_commands(#[case] args: &[&str], #[case] expected: Option<i32>) {
    assert_eq!(expected, treetime(args, &[]).code);
  }

  #[test]
  fn test_cli_schema_write_prints_the_config_schema() {
    let run = treetime(&["schema", "write", "--for", "timetree", "-o", "-"], &[]);
    let schema: serde_json::Value = serde_json::from_str(&run.stdout).unwrap();
    assert_eq!((Some(0), Some("TimetreeConfig")), (run.code, schema["title"].as_str()));
  }

  #[test]
  fn test_cli_pipeline_dry_run_prints_the_plan_and_writes_nothing() {
    let dir = tempdir().unwrap();
    let out = dir.path().join("out");
    let run = treetime(
      &[
        "pipeline",
        "--config",
        &data_path("zika/20/pipeline-dated-geography.yaml"),
        "--dry-run",
        "-O",
        out.to_str().unwrap(),
      ],
      &[],
    );
    assert_eq!(
      (Some(0), true, false),
      (run.code, run.stdout.contains(out.to_str().unwrap()), out.exists())
    );
  }

  mod helpers {
    use std::fs;
    use std::path::Path;
    use std::process::Command;

    pub(crate) const ESC: char = '\u{1b}';

    #[derive(Debug, PartialEq, Eq)]
    pub(crate) struct Run {
      pub(crate) code: Option<i32>,
      pub(crate) stdout: String,
      pub(crate) stderr: String,
    }

    pub(crate) fn treetime(args: &[&str], env: &[(&str, &str)]) -> Run {
      let output = Command::new(env!("CARGO_BIN_EXE_treetime"))
        .args(args)
        .env_remove("NO_COLOR")
        .env_remove("CLICOLOR")
        .env_remove("CLICOLOR_FORCE")
        .env_remove("RUST_BACKTRACE")
        .env_remove("RUST_LIB_BACKTRACE")
        .envs(env.iter().copied())
        .output()
        .unwrap();
      Run {
        code: output.status.code(),
        stdout: String::from_utf8(output.stdout).unwrap(),
        stderr: String::from_utf8(output.stderr).unwrap(),
      }
    }

    pub(crate) fn data_path(relative: &str) -> String {
      Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../data")
        .join(relative)
        .to_str()
        .unwrap()
        .to_owned()
    }

    pub(crate) fn write_file(dir: &Path, name: &str, text: &str) -> String {
      let path = dir.join(name);
      fs::write(&path, text).unwrap();
      path.to_str().unwrap().to_owned()
    }
  }
}
