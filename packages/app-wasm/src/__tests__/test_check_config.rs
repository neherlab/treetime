#[cfg(test)]
pub(crate) mod tests {
  use crate::check_config::{CheckConfigRequest, CheckConfigResponse, check_config};
  use crate::check_inputs::{AlignmentFacts, InputFacts, TreeFacts};
  use crate::run_checks::{CheckLevel, RunCheck};
  use crate::web_command::WebCommand;
  use app_commands::config::directive::schema_directive;
  use app_commands::config::source::{ConfigProblem, ConfigSpan};
  use app_commands::json_value::SparseConfig;
  use treetime_utils::io::json::from_json_value;
  use treetime_utils::io::json::to_json_value;

  use crate::config::code::CodeLineKind;
  use helpers::{fresh_draft, valid_config};
  use indoc::indoc;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use serde_json::{Value, json};
  use std::path::PathBuf;
  use treetime_utils::assert_error;
  use treetime_utils::o;

  const SEQUENCE_LENGTH_REQUIRED: &str =
    "--sequence-length is required without an alignment: the time inference needs the sequence length";

  const SEQUENCE_LENGTH_WITH_ALIGNMENT: &str = "--sequence-length applies only without --alignment: the run takes \
                                                the sequence length from the alignment, and an alignment of \
                                                variable sites with a separate genome length is not supported";

  const MARGINAL_NEEDS_ALIGNMENT: &str =
    "--branch-length-mode=marginal requires an alignment: add --alignment or use --branch-length-mode=input";

  #[test]
  fn test_check_config_valid_yaml_returns_config_with_defaults() {
    let response = check_config(&CheckConfigRequest {
      command: WebCommand::Timetree,
      text: indoc! {r#"
        "$schema": "https://example.org/input-config-timetree.schema.json"
        tree: data/zika/20/tree.nwk
        metadata: data/zika/20/metadata.tsv
        alignment: [data/zika/20/aln.fasta.xz]
        max_iter: 4
      "#}
      .to_owned(),
      inputs: SparseConfig::default(),
      input_facts: None,
      replace_inputs: SparseConfig::default(),
    });
    let CheckConfigResponse::Valid { config, .. } = response else {
      panic!("expected a valid config, got {response:?}");
    };
    assert_eq!(
      (json!("data/zika/20/tree.nwk"), json!(4), json!(4.0), None),
      (
        config["tree"].clone(),
        config["max_iter"].clone(),
        config["clock_filter"].clone(),
        config.get("$schema").cloned()
      )
    );
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::timetree_defaults( WebCommand::Timetree,  json!(null),         json!(["nwk", "nexus", "auspice", "divergence-nwk", "divergence-nexus", "node-data", "model", "sequences", "clock-model", "dates", "tracelog", "rtt"]))]
  #[case::timetree_chosen(   WebCommand::Timetree,  json!(["nwk"]),      json!(["nwk", "auspice", "tracelog", "rtt", "model"]))]
  #[case::timetree_has_one(  WebCommand::Timetree,  json!(["tracelog"]), json!(["tracelog", "auspice", "rtt", "model"]))]
  #[case::clock_defaults(    WebCommand::Clock,     json!(null),         json!(["nwk", "nexus", "clock-model", "rtt", "rtt-chart", "auspice"]))]
  #[case::clock_all(         WebCommand::Clock,     json!(["all"]),      json!(["all"]))]
  #[case::ancestral_defaults(WebCommand::Ancestral, json!(null),         json!(["nwk", "nexus", "node-data", "model", "sequences", "auspice"]))]
  #[case::optimize_defaults( WebCommand::Optimize,  json!(null),         json!(["nwk", "nexus", "node-data", "model", "auspice"]))]
  #[case::prune_defaults(    WebCommand::Prune,     json!(null),         json!(["nwk", "nexus", "auspice"]))]
  #[case::prune_chosen(      WebCommand::Prune,     json!(["mat-pb"]),   json!(["mat-pb", "auspice"]))]
  #[case::build_defaults(    WebCommand::Build,     json!(null),         json!(["nwk", "nexus", "auspice"]))]
  #[trace]
  fn test_check_config_adds_the_outputs_the_views_read(
    #[case] command: WebCommand,
    #[case] chosen: Value,
    #[case] expected: Value,
  ) {
    let mut settings = match command {
      WebCommand::Timetree => json!({ "tree": "t.nwk", "metadata": "m.tsv", "alignment": ["a.fasta"] }),
      WebCommand::Clock => json!({ "tree": "t.nwk", "metadata": "m.tsv" }),
      WebCommand::Ancestral | WebCommand::Optimize | WebCommand::Prune => {
        json!({ "tree": "t.nwk", "alignment": ["a.fasta"] })
      },
      WebCommand::Build => json!({ "alignment": ["a.fasta"], "tree_builder": "native-parsimony" }),
    };
    if !chosen.is_null() {
      settings["output_selection"] = chosen;
    }
    let config = valid_config(command, &settings.to_string());
    assert_eq!(
      (expected, json!("out")),
      (config["output_selection"].clone(), config["output_all"].clone())
    );
  }

  #[test]
  fn test_check_config_keeps_the_output_settings_of_the_text() {
    let config = valid_config(
      WebCommand::Prune,
      indoc! {r#"
        tree: t.nwk
        output_all: results
        output_selection: [auspice]
        output_tree_nwk: trees/pruned.nwk
      "#},
    );
    assert_eq!(
      (json!("results"), json!(["auspice"]), json!("trees/pruned.nwk")),
      (
        config["output_all"].clone(),
        config["output_selection"].clone(),
        config["output_tree_nwk"].clone()
      )
    );
  }

  #[test]
  fn test_check_config_adds_no_folder_when_the_file_paths_write_the_outputs_the_views_read() {
    let config = valid_config(WebCommand::Prune, "tree: t.nwk\noutput_tree_auspice: pruned.json\n");
    assert_eq!(
      (None, json!([]), json!("pruned.json")),
      (
        config.get("output_all").cloned(),
        config["output_selection"].clone(),
        config["output_tree_auspice"].clone()
      )
    );
  }

  #[test]
  fn test_check_config_command_line_writes_the_output_settings() {
    let response = check_config(&CheckConfigRequest {
      command: WebCommand::Prune,
      text: "tree: t.nwk\noutput_tree_nwk: trees/pruned.nwk\n".to_owned(),
      inputs: SparseConfig::default(),
      input_facts: None,
      replace_inputs: SparseConfig::default(),
    });
    let CheckConfigResponse::Valid { code, .. } = response else {
      panic!("expected a valid config, got {response:?}");
    };
    assert_eq!(
      vec!["--output-all out", "--output-tree-nwk trees/pruned.nwk"],
      code
        .command_line
        .iter()
        .filter(|line| line.kind == CodeLineKind::Output)
        .map(|line| line.text.as_str())
        .collect::<Vec<_>>()
    );
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::absolute(      "output_tree_nwk: /etc/tree.nwk",     Some("/output_tree_nwk"))]
  #[case::parent(        "output_tree_nwk: ../tree.nwk",       Some("/output_tree_nwk"))]
  #[case::parent_inside( "output_tree_nwk: a/../../tree.nwk",  Some("/output_tree_nwk"))]
  #[case::standard_out(  "output_tree_nwk: '-'",               Some("/output_tree_nwk"))]
  #[case::folder(        "output_all: /tmp/out",               Some("/output_all"))]
  #[case::inside(        "output_tree_nwk: a/../tree.nwk",     None)]
  #[case::relative(      "output_all: results",                None)]
  #[trace]
  fn test_check_config_rejects_output_paths_outside_the_working_folder(
    #[case] output: &str,
    #[case] rejected_at: Option<&str>,
  ) {
    let response = check_config(&CheckConfigRequest {
      command: WebCommand::Prune,
      text: format!("tree: t.nwk\n{output}\n"),
      inputs: SparseConfig::default(),
      input_facts: None,
      replace_inputs: SparseConfig::default(),
    });
    let rejected = match response {
      CheckConfigResponse::Valid { .. } => None,
      CheckConfigResponse::Invalid { problems, .. } => problems
        .into_iter()
        .find(|problem| problem.code == "config::output-path")
        .and_then(|problem| problem.pointer),
    };
    assert_eq!(rejected_at.map(str::to_owned), rejected);
  }

  #[test]
  fn test_check_config_accepts_json_text() {
    let response = check_config(&CheckConfigRequest {
      command: WebCommand::Ancestral,
      text: r#"{ "tree": "t.nwk", "alignment": ["a.fasta"], "method_anc": "parsimony" }"#.to_owned(),
      inputs: SparseConfig::default(),
      input_facts: None,
      replace_inputs: SparseConfig::default(),
    });
    let CheckConfigResponse::Valid { config, .. } = response else {
      panic!("expected a valid config, got {response:?}");
    };
    assert_eq!(json!("parsimony"), config["method_anc"]);
  }

  #[test]
  fn test_check_config_a_setting_without_effect_blocks_at_both_settings() {
    let response = check_config(&CheckConfigRequest {
      command: WebCommand::Ancestral,
      text: "tree: t.nwk\nalignment: [a.fasta]\nmethod_anc: parsimony\nmodel: infer\n".to_owned(),
      inputs: SparseConfig::default(),
      input_facts: None,
      replace_inputs: SparseConfig::default(),
    });
    let CheckConfigResponse::Invalid { checks, .. } = response else {
      panic!("expected an invalid config, got {response:?}");
    };
    assert_eq!(
      vec![(
        o!("config-0"),
        o!("--model applies only with --method-anc marginal: parsimony reconstruction uses no substitution model"),
        vec![o!("model"), o!("method_anc")]
      )],
      checks
        .into_iter()
        .map(|check| (check.id, check.text, check.settings))
        .collect::<Vec<_>>()
    );
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::ancestral_parsimony( WebCommand::Ancestral, json!({ "method_anc": "parsimony" }))]
  #[case::optimize_dense(      WebCommand::Optimize,  json!({ "representation": "dense" }))]
  #[case::timetree_opt(        WebCommand::Timetree,  json!({ "coalescent": "opt" }))]
  #[case::timetree_input_mode( WebCommand::Timetree,  json!({ "branch_length_mode": "input" }))]
  #[trace]
  fn test_check_config_the_defaults_of_a_fresh_draft_give_no_setting(
    #[case] command: WebCommand,
    #[case] settings: Value,
  ) {
    let mut draft = fresh_draft(command);
    draft.extend(settings.as_object().unwrap().clone());
    let response = check_config(&CheckConfigRequest {
      command,
      text: Value::Object(draft).to_string(),
      inputs: SparseConfig::default(),
      input_facts: None,
      replace_inputs: SparseConfig::default(),
    });
    assert!(
      matches!(response, CheckConfigResponse::Valid { .. }),
      "expected a valid config, got {response:?}"
    );
  }

  #[test]
  fn test_check_config_unknown_field_is_invalid_with_location() {
    let text = "tree: t.nwk\ndefinitely_not_a_real_field: 1\n";
    let response = check_config(&CheckConfigRequest {
      command: WebCommand::Ancestral,
      text: text.to_owned(),
      inputs: SparseConfig::default(),
      input_facts: None,
      replace_inputs: SparseConfig::default(),
    });
    let CheckConfigResponse::Invalid {
      message,
      causes,
      problems,
      rendered,
      ..
    } = response
    else {
      panic!("expected an invalid config, got {response:?}");
    };
    assert_eq!(
      (
        "invalid configuration: unknown field `definitely_not_a_real_field`",
        vec![],
        vec![ConfigProblem {
          code: "config::unknown-field".to_owned(),
          message: "unknown field `definitely_not_a_real_field`".to_owned(),
          pointer: Some(o!("/definitely_not_a_real_field")),
          span: Some(ConfigSpan {
            offset: text.find("definitely").unwrap(),
            length: "definitely_not_a_real_field".len(),
          }),
          help: None,
        }],
      ),
      (message.as_str(), causes, problems)
    );
    assert!(rendered.is_some_and(|rendered| rendered.contains("definitely_not_a_real_field: 1")));
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::misspelled(   "margnal", "did you mean `marginal`? Valid values: `marginal`, `parsimony`")]
  #[case::removed_joint("joint",   "valid values: `marginal`, `parsimony`")]
  #[trace]
  fn test_check_config_wrong_enum_value_is_invalid(#[case] value: &str, #[case] expected_help: &str) {
    let response = check_config(&CheckConfigRequest {
      command: WebCommand::Ancestral,
      text: format!("tree: t.nwk\nmethod_anc: {value}\n"),
      inputs: SparseConfig::default(),
      input_facts: None,
      replace_inputs: SparseConfig::default(),
    });
    let CheckConfigResponse::Invalid { message, problems, .. } = response else {
      panic!("expected an invalid config, got {response:?}");
    };
    assert_eq!(
      (
        format!("invalid configuration: method_anc: `{value}` is not a valid value"),
        vec!["config::enum".to_owned()],
        vec![Some(expected_help.to_owned())],
      ),
      (
        message,
        problems.iter().map(|problem| problem.code.clone()).collect::<Vec<_>>(),
        problems.iter().map(|problem| problem.help.clone()).collect::<Vec<_>>(),
      )
    );
  }

  #[test]
  fn test_check_config_without_folder_keeps_relative_paths() {
    let response = check_config(&CheckConfigRequest {
      command: WebCommand::Ancestral,
      text: "tree: tree.nwk\nalignment: [a.fasta]\n".to_owned(),
      inputs: SparseConfig::default(),
      input_facts: None,
      replace_inputs: SparseConfig::default(),
    });
    let CheckConfigResponse::Valid { config, .. } = response else {
      panic!("expected a valid config, got {response:?}");
    };
    assert_eq!(json!("tree.nwk"), config["tree"]);
  }

  #[rstest]
  #[trace]
  fn test_check_config_accepts_the_fresh_draft_of_each_command(
    #[values(
      WebCommand::Timetree,
      WebCommand::Optimize,
      WebCommand::Prune,
      WebCommand::Ancestral,
      WebCommand::Clock
    )]
    command: WebCommand,
  ) {
    let draft = fresh_draft(command);
    let response = check_config(&CheckConfigRequest {
      command,
      text: serde_json::to_string(&draft).unwrap(),
      inputs: SparseConfig::default(),
      input_facts: None,
      replace_inputs: SparseConfig::default(),
    });
    assert!(
      matches!(response, CheckConfigResponse::Valid { .. }),
      "{command}: {response:?}"
    );
  }

  #[test]
  fn test_check_config_rejects_a_command_line_only_command_named_by_the_schema_of_the_text() {
    let response = check_config(&CheckConfigRequest {
      command: WebCommand::Ancestral,
      text: include_str!("../../../../data/zika/20/mugration-country-weights.yaml").to_owned(),
      inputs: SparseConfig::default(),
      input_facts: None,
      replace_inputs: SparseConfig::default(),
    });
    let CheckConfigResponse::Invalid { message, .. } = response else {
      panic!("expected an invalid config, got {response:?}");
    };
    assert_eq!(
      "the command `mugration` is available in the command-line tool only",
      message
    );
  }

  #[test]
  fn test_check_config_rejects_a_null_value() {
    let response = check_config(&CheckConfigRequest {
      command: WebCommand::Timetree,
      text: "tree: t.nwk\nclock_rate: null\n".to_owned(),
      inputs: SparseConfig::default(),
      input_facts: None,
      replace_inputs: SparseConfig::default(),
    });
    let CheckConfigResponse::Invalid { message, .. } = response else {
      panic!("expected an invalid config, got {response:?}");
    };
    assert_eq!(
      "invalid configuration: clock_rate: null is not of type \"number\"",
      message
    );
  }

  #[test]
  fn test_check_config_missing_required_input_uses_cli_wording() {
    let response = check_config(&CheckConfigRequest {
      command: WebCommand::Clock,
      text: "tree: t.nwk\n".to_owned(),
      inputs: SparseConfig::default(),
      input_facts: None,
      replace_inputs: SparseConfig::default(),
    });
    let CheckConfigResponse::Invalid {
      message,
      problems,
      rendered,
      ..
    } = response
    else {
      panic!("expected an invalid config, got {response:?}");
    };
    assert_eq!(
      (
        "the following required arguments were not provided:\n  --metadata <FILE>",
        0,
        None
      ),
      (message.as_str(), problems.len(), rendered)
    );
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::alignment(                   "alignment: [a.fasta]",                                None)]
  #[case::auto_sequence_length(        "sequence_length: 1000",                               None)]
  #[case::input_sequence_length(       "branch_length_mode: input\nsequence_length: 1000",     None)]
  #[case::auto_neither(                "max_iter: 2",                                         Some((["alignment", "sequence_length"],    SEQUENCE_LENGTH_REQUIRED)))]
  #[case::input_neither(               "branch_length_mode: input",                           Some((["alignment", "sequence_length"],    SEQUENCE_LENGTH_REQUIRED)))]
  #[case::zero_sequence_length(        "branch_length_mode: input\nsequence_length: 0",        Some((["alignment", "sequence_length"],    SEQUENCE_LENGTH_REQUIRED)))]
  #[case::marginal_without_alignment(  "branch_length_mode: marginal\nsequence_length: 1000",  Some((["alignment", "branch_length_mode"], MARGINAL_NEEDS_ALIGNMENT)))]
  #[case::alignment_and_length(        "alignment: [a.fasta]\nsequence_length: 1000",          Some((["sequence_length", "alignment"],    SEQUENCE_LENGTH_WITH_ALIGNMENT)))]
  #[trace]
  fn test_check_config_timetree_blocks_a_run_without_sequence_length(
    #[case] settings: &str,
    #[case] expected: Option<([&str; 2], &str)>,
  ) {
    let response = check_config(&CheckConfigRequest {
      command: WebCommand::Timetree,
      text: format!("tree: t.nwk\nmetadata: m.tsv\n{settings}\n"),
      inputs: SparseConfig::default(),
      input_facts: None,
      replace_inputs: SparseConfig::default(),
    });
    let expected = expected
      .map(|(settings, text)| RunCheck {
        id: o!("config-0"),
        level: CheckLevel::Block,
        text: o!(text),
        settings: settings.iter().map(|setting| (*setting).to_owned()).collect(),
        fix: None,
      })
      .into_iter()
      .collect::<Vec<_>>();
    let checks = match response {
      CheckConfigResponse::Valid { checks, .. } | CheckConfigResponse::Invalid { checks, .. } => checks,
    };
    assert_eq!(expected, checks);
  }

  #[test]
  fn test_check_config_yaml_syntax_error_is_invalid() {
    let response = check_config(&CheckConfigRequest {
      command: WebCommand::Clock,
      text: "tree: t.nwk\ntree: other.nwk\n".to_owned(),
      inputs: SparseConfig::default(),
      input_facts: None,
      replace_inputs: SparseConfig::default(),
    });
    let CheckConfigResponse::Invalid { message, problems, .. } = response else {
      panic!("expected an invalid config, got {response:?}");
    };
    assert_eq!(
      (
        "invalid configuration: could not parse config: Unexpected: duplicate map key \"tree\" at line 2 column 1 (path: tree)",
        vec!["config::syntax".to_owned()]
      ),
      (
        message.lines().next().unwrap_or_default(),
        problems.iter().map(|problem| problem.code.clone()).collect::<Vec<_>>()
      )
    );
  }

  #[test]
  fn test_check_config_response_serializes_with_status_tag() {
    let response = check_config(&CheckConfigRequest {
      command: WebCommand::Prune,
      text: "tree: t.nwk\n".to_owned(),
      inputs: SparseConfig::default(),
      input_facts: None,
      replace_inputs: SparseConfig::default(),
    });
    let value = to_json_value(&response).unwrap();
    assert_eq!(
      (json!("valid"), json!("prune")),
      (value["status"].clone(), value["command"].clone())
    );
  }

  #[test]
  fn test_check_config_request_rejects_unknown_command() {
    let result = from_json_value::<CheckConfigRequest>(&json!({ "command": "transmission", "text": "" }));
    assert_error!(
      result,
      "When converting a JSON value: Unexpected: unknown variant `transmission` of WebCommand, expected one of `timetree`, `clock`, `ancestral`, `optimize`, `prune`, `build`"
    );
  }

  #[test]
  fn test_check_config_schema_directive_selects_the_command() {
    let text = format!(
      "{}\ntree: t.nwk\nalignment: [a.fasta]\ncollapse_empty: true\n",
      schema_directive("prune")
    );
    let response = check_config(&CheckConfigRequest {
      command: WebCommand::Timetree,
      text,
      inputs: SparseConfig::default(),
      input_facts: None,
      replace_inputs: SparseConfig::default(),
    });
    let CheckConfigResponse::Valid { command, config, .. } = response else {
      panic!("expected a valid config, got {response:?}");
    };
    assert_eq!(
      (WebCommand::Prune, json!(true)),
      (command, config["collapse_empty"].clone())
    );
  }

  #[test]
  fn test_check_config_directive_of_a_command_the_app_does_not_run_keeps_the_requested_command() {
    let text = format!("{}\ntree: t.nwk\n", schema_directive("pipeline"));
    let response = check_config(&CheckConfigRequest {
      command: WebCommand::Prune,
      text,
      inputs: SparseConfig::default(),
      input_facts: None,
      replace_inputs: SparseConfig::default(),
    });
    let CheckConfigResponse::Valid { command, .. } = response else {
      panic!("expected a valid config, got {response:?}");
    };
    assert_eq!(WebCommand::Prune, command);
  }

  #[test]
  fn test_check_config_adds_the_inputs_the_text_does_not_set() {
    let inputs = json!({ "tree": "draft.nwk", "alignment": ["draft.fasta"], "metadata": "draft.tsv" });
    let response = check_config(&CheckConfigRequest {
      command: WebCommand::Ancestral,
      text: "alignment: [\"text.fasta\"]\nrepresentation: dense".to_owned(),
      inputs: SparseConfig(inputs.as_object().unwrap().clone()),
      input_facts: None,
      replace_inputs: SparseConfig::default(),
    });
    let CheckConfigResponse::Valid { config, .. } = response else {
      panic!("expected a valid config, got {response:?}");
    };
    assert_eq!(
      (json!("draft.nwk"), json!(["text.fasta"]), json!("dense")),
      (
        config["tree"].clone(),
        config["alignment"].clone(),
        config["representation"].clone()
      )
    );
  }

  #[test]
  fn test_check_config_replace_inputs_swaps_the_paths_of_an_example_config() {
    let replacements = json!({
      "tree": "inputs/1/tree.nwk",
      "alignment": ["inputs/2/aln.fasta.xz"],
      "remove_file": "inputs/3/prune-nodes.txt",
    });
    let response = check_config(&CheckConfigRequest {
      command: WebCommand::Prune,
      text: include_str!("../../../../data/ebola/20/prune-remove.yaml").to_owned(),
      inputs: SparseConfig::default(),
      input_facts: None,
      replace_inputs: SparseConfig(replacements.as_object().unwrap().clone()),
    });
    let CheckConfigResponse::Valid { config, code, .. } = response else {
      panic!("expected a valid config, got {response:?}");
    };
    assert_eq!(
      (
        json!("inputs/1/tree.nwk"),
        json!(["inputs/2/aln.fasta.xz"]),
        json!("inputs/3/prune-nodes.txt"),
        true
      ),
      (
        config["tree"].clone(),
        config["alignment"].clone(),
        config["remove_file"].clone(),
        code
          .command_line
          .iter()
          .any(|line| line.text == "--remove-file inputs/3/prune-nodes.txt")
      )
    );
  }

  #[test]
  fn test_check_config_replace_inputs_rejects_a_setting_that_is_not_an_input() {
    let response = check_config(&CheckConfigRequest {
      command: WebCommand::Clock,
      text: "tree: tree.nwk\nmetadata: metadata.tsv\n".to_owned(),
      inputs: SparseConfig::default(),
      input_facts: None,
      replace_inputs: SparseConfig(json!({ "reroot": "oldest" }).as_object().unwrap().clone()),
    });
    let CheckConfigResponse::Invalid { message, .. } = response else {
      panic!("expected an invalid config, got {response:?}");
    };
    assert_eq!(
      "`replace_inputs` names `reroot`, which is not an input setting of the command",
      message
    );
  }

  #[test]
  fn test_check_config_replace_inputs_checks_the_type_of_the_values() {
    let response = check_config(&CheckConfigRequest {
      command: WebCommand::Clock,
      text: "tree: tree.nwk\nmetadata: metadata.tsv\n".to_owned(),
      inputs: SparseConfig::default(),
      input_facts: None,
      replace_inputs: SparseConfig(json!({ "tree": 5 }).as_object().unwrap().clone()),
    });
    let CheckConfigResponse::Invalid { problems, .. } = response else {
      panic!("expected an invalid config, got {response:?}");
    };
    assert_eq!(
      vec![o!("config::type")],
      problems.into_iter().map(|problem| problem.code).collect::<Vec<_>>()
    );
  }

  #[test]
  fn test_check_config_problems_keep_their_places_in_the_text_when_inputs_are_added() {
    let text = "definitely_not_a_real_field: 1";
    let response = check_config(&CheckConfigRequest {
      command: WebCommand::Prune,
      text: text.to_owned(),
      inputs: SparseConfig(json!({ "tree": "draft.nwk" }).as_object().unwrap().clone()),
      input_facts: None,
      replace_inputs: SparseConfig::default(),
    });
    let CheckConfigResponse::Invalid { problems, .. } = response else {
      panic!("expected an invalid config, got {response:?}");
    };
    assert_eq!(
      vec![Some(ConfigSpan {
        offset: 0,
        length: "definitely_not_a_real_field".len(),
      })],
      problems.into_iter().map(|problem| problem.span).collect::<Vec<_>>()
    );
  }

  #[test]
  fn test_check_config_invalid_lists_messages_and_blocking_checks() {
    let response = check_config(&CheckConfigRequest {
      command: WebCommand::Ancestral,
      text: "tree: t.nwk\nmethod_anc: margnal\n".to_owned(),
      inputs: SparseConfig::default(),
      input_facts: None,
      replace_inputs: SparseConfig::default(),
    });
    let CheckConfigResponse::Invalid { messages, checks, .. } = response else {
      panic!("expected an invalid config, got {response:?}");
    };
    assert_eq!(
      (
        messages.clone(),
        vec![
          (o!("missing-alignment"), CheckLevel::Block, o!("Add an alignment file.")),
          (o!("config-0"), CheckLevel::Block, messages[0].clone()),
        ]
      ),
      (
        messages,
        checks
          .into_iter()
          .map(|check| (check.id, check.level, check.text))
          .collect::<Vec<_>>()
      )
    );
  }

  #[test]
  fn test_check_config_valid_classifies_the_input_facts() {
    let facts = InputFacts {
      alignments: vec![AlignmentFacts {
        number: 1,
        path: PathBuf::from("a.fasta"),
        sequences: 2,
        min_length: 4,
        max_length: 4,
        duplicate_names: vec![],
        tips_without_sequence: Some(vec![o!("A")]),
        variable_sites: None,
      }],
      tree: Some(TreeFacts {
        tips: 3,
        internal_nodes: 2,
        polytomies: 0,
        unnamed_tips: 0,
        duplicate_node_names: vec![],
      }),
      ..InputFacts::default()
    };
    let response = check_config(&CheckConfigRequest {
      command: WebCommand::Ancestral,
      text: "tree: t.nwk\nalignment: [a.fasta]\n".to_owned(),
      inputs: SparseConfig::default(),
      input_facts: Some(facts),
      replace_inputs: SparseConfig::default(),
    });
    let CheckConfigResponse::Valid { checks, code, .. } = response else {
      panic!("expected a valid config, got {response:?}");
    };
    assert_eq!(
      (
        vec![o!(
          "1 of 3 tree tips have no sequence in the alignment: A. TreeTime treats their sequences as unknown."
        )],
        o!(
          "treetime ancestral \\\n  --alignment a.fasta \\\n  --tree t.nwk \\\n  --output-selection 'nwk,nexus,node-data,model,sequences,auspice' \\\n  --output-all out"
        )
      ),
      (
        checks.into_iter().map(|check| check.text).collect::<Vec<_>>(),
        code.command_line_text
      )
    );
  }

  pub(crate) mod helpers {
    use crate::check_config::{CheckConfigRequest, CheckConfigResponse, check_config};
    use crate::check_inputs::InputNeed;
    use crate::config::catalog::command_settings;
    use crate::web_command::WebCommand;
    use app_commands::input_kind::InputKind;
    use app_commands::json_value::SparseConfig;
    use serde_json::{Map, Value, json};
    use treetime_utils::o;

    pub(crate) fn fresh_draft(command: WebCommand) -> Map<String, Value> {
      let mut draft = Map::new();
      for spec in command_settings(command).unwrap().settings {
        if let Some(default) = spec.default_value {
          draft.insert(spec.key, default.0);
        }
      }
      for input in command
        .inputs()
        .iter()
        .filter(|input| input.need != InputNeed::Optional)
      {
        let (key, value) = match input.kind {
          InputKind::Tree => ("tree", json!("t.nwk")),
          InputKind::Metadata => ("metadata", json!("m.tsv")),
          InputKind::Alignment => ("alignment", json!(["a.fasta"])),
          InputKind::Annotation => unreachable!("an annotation is an optional input"),
        };
        draft.insert(o!(key), value);
      }
      draft
    }

    pub(crate) fn valid_config(command: WebCommand, text: &str) -> Map<String, Value> {
      let response = check_config(&CheckConfigRequest {
        command,
        text: text.to_owned(),
        inputs: SparseConfig::default(),
        input_facts: None,
        replace_inputs: SparseConfig::default(),
      });
      let CheckConfigResponse::Valid { config, .. } = response else {
        panic!("expected a valid config, got {response:?}");
      };
      config.0
    }
  }
}
