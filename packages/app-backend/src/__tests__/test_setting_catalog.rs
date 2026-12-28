#[cfg(test)]
mod tests {
  use crate::check_inputs::{BuildTreeRole, InputNeed, InputSlot};
  use crate::command::offered_commands;
  use crate::config::catalog::{SettingKind, SettingRole, command_settings};
  use app_commands::command::AppCommand;
  use app_commands::input_kind::InputKind;
  use helpers::spec;
  use itertools::Itertools;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use serde_json::{Value, json};
  use treetime_utils::{o, vec_of_owned};

  #[rstest]
  #[case::homoplasy(AppCommand::Homoplasy)]
  #[case::mugration(AppCommand::Mugration)]
  #[trace]
  fn test_setting_catalog_has_no_settings_of_a_command_line_only_command(#[case] command: AppCommand) {
    assert_eq!(
      format!("the command `{command}` is available in the command-line tool only"),
      command_settings(command).unwrap_err().to_string()
    );
  }

  #[test]
  fn test_setting_catalog_settings_are_ordered_by_group() {
    for command in offered_commands() {
      let settings = command_settings(command).unwrap();
      let group_order = settings
        .settings
        .iter()
        .map(|spec| settings.groups.iter().position(|group| *group == spec.group).unwrap())
        .collect_vec();
      assert!(group_order.is_sorted(), "{command}: {group_order:?}");
    }
  }

  #[test]
  fn test_setting_catalog_has_every_leaf_of_the_config_once() {
    for command in offered_commands() {
      let keys = command_settings(command)
        .unwrap()
        .settings
        .into_iter()
        .map(|spec| spec.key)
        .sorted()
        .collect_vec();
      let unique = keys.iter().unique().count();
      assert_eq!(keys.len(), unique, "{command}");
    }
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::keep_root(               AppCommand::Clock,    "keep_root",          vec_of_owned!["outgroup", "reroot"])]
  #[case::reroot(                  AppCommand::Clock,    "reroot",             vec_of_owned!["keep_root", "outgroup"])]
  #[case::none(                    AppCommand::Timetree, "max_iter",           vec![])]
  #[trace]
  fn test_setting_catalog_conflicts_are_symmetric(
    #[case] command: AppCommand,
    #[case] key: &str,
    #[case] expected: Vec<String>,
  ) {
    assert_eq!(expected, spec(command, key).conflicts);
  }

  #[test]
  fn test_setting_catalog_description_splits_into_help_and_more() {
    let confidence = spec(AppCommand::Timetree, "confidence");
    assert_eq!(
      (
        "Estimate the 90% intervals of the node dates",
        "Runs a final marginal round of the time inference after the iterations and writes the 90% interval of every dated node. The intervals include the clock rate uncertainty when one is known: `--clock-std-dev` for a given rate, or the Gaussian estimate of an estimated rate. The rate uncertainty is added by inferring the dates again at the rate plus and minus one standard deviation and combining both parts in quadrature."
      ),
      (confidence.help.as_str(), confidence.more.as_str())
    );
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::model(           AppCommand::Ancestral, "model",           (None,            Some(json!("infer"))))]
  #[case::representation(  AppCommand::Optimize,  "representation",  (None,            Some(json!("auto"))))]
  #[case::partition_rates( AppCommand::Timetree,  "partition_rates", (None,            Some(json!("estimate"))))]
  #[case::n_skyline(       AppCommand::Timetree,  "n_skyline",       (None,            Some(json!(20))))]
  #[case::gen_per_year(    AppCommand::Timetree,  "gen_per_year",    (None,            Some(json!(50.0))))]
  #[case::without_default( AppCommand::Timetree,  "seed",            (None,            None))]
  #[case::with_default(    AppCommand::Timetree,  "max_iter",        (Some(json!(2)),  None))]
  #[trace]
  fn test_setting_catalog_documented_default_leaves_the_setting_unset(
    #[case] command: AppCommand,
    #[case] key: &str,
    #[case] expected: (Option<Value>, Option<Value>),
  ) {
    let spec = spec(command, key);
    assert_eq!(
      expected,
      (
        spec.default_value.map(Value::from),
        spec.documented_default.map(Value::from)
      )
    );
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::setting(       AppCommand::Timetree,  "clock_filter",       SettingRole::Setting)]
  #[case::input(         AppCommand::Timetree,  "tree",               SettingRole::Input)]
  #[case::input_list(    AppCommand::Ancestral, "alignment",          SettingRole::Input)]
  #[case::input_template(AppCommand::Ancestral, "translations",       SettingRole::InputTemplate)]
  #[case::output(        AppCommand::Timetree,  "output_clock_model", SettingRole::Output)]
  #[case::chart(         AppCommand::Clock,     "output_rtt_chart", SettingRole::Output)]
  #[trace]
  fn test_setting_catalog_role(#[case] command: AppCommand, #[case] key: &str, #[case] role: SettingRole) {
    assert_eq!(role, spec(command, key).role);
  }

  #[test]
  fn test_setting_catalog_every_enum_value_has_a_command_line_spelling() {
    for command in offered_commands() {
      let cli = command.cli_command();
      for spec in command_settings(command).unwrap().settings {
        let arg = cli
          .get_arguments()
          .find(|arg| arg.get_long() == spec.flag.strip_prefix("--"))
          .unwrap();
        let spellings = arg
          .get_possible_values()
          .iter()
          .map(|value| value.get_name().replace(['-', '_'], "").to_lowercase())
          .collect_vec();
        let parses = |value: &str| {
          matches!(spec.kind, SettingKind::EnumOrText | SettingKind::SharedParams)
            && cli
              .clone()
              .try_get_matches_from([cli.get_name().to_owned(), format!("{}={value}", spec.flag)])
              .is_ok()
        };
        for option in &spec.options {
          assert!(
            spellings.contains(&option.value.replace(['-', '_'], "").to_lowercase()) || parses(&option.value),
            "{command}: `{}` value `{}` has no command-line spelling among {spellings:?}",
            spec.key,
            option.value
          );
        }
      }
    }
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::timetree( AppCommand::Timetree,  true,  &[(InputKind::Tree, InputNeed::Required), (InputKind::Metadata, InputNeed::Required), (InputKind::Alignment, InputNeed::Recommended), (InputKind::Annotation, InputNeed::Optional)])]
  #[case::clock(    AppCommand::Clock,     true,  &[(InputKind::Tree, InputNeed::Required), (InputKind::Metadata, InputNeed::Required)])]
  #[case::ancestral(AppCommand::Ancestral, false, &[(InputKind::Tree, InputNeed::Required), (InputKind::Alignment, InputNeed::Required), (InputKind::Annotation, InputNeed::Optional)])]
  #[case::optimize( AppCommand::Optimize,  false, &[(InputKind::Tree, InputNeed::Required), (InputKind::Alignment, InputNeed::Required), (InputKind::Annotation, InputNeed::Optional)])]
  #[case::prune(    AppCommand::Prune,     false, &[(InputKind::Tree, InputNeed::Required), (InputKind::Alignment, InputNeed::Optional)])]
  #[trace]
  fn test_setting_catalog_inputs_of_command(
    #[case] command: AppCommand,
    #[case] uses_dates: bool,
    #[case] inputs: &[(InputKind, InputNeed)],
  ) {
    let settings = command_settings(command).unwrap();
    let expected = inputs.iter().map(|(kind, need)| (*kind, *need)).collect_vec();
    let actual = settings.inputs.iter().map(|input| (input.kind, input.need)).collect_vec();
    assert_eq!((uses_dates, expected), (settings.uses_dates, actual));
  }

  #[test]
  fn test_setting_catalog_input_slots_describe_the_readers() {
    let settings = command_settings(AppCommand::Timetree).unwrap();
    assert_eq!(
      vec![
        InputSlot {
          kind: InputKind::Tree,
          need: InputNeed::Required,
          build_tree_role: Some(BuildTreeRole::Built),
          label: o!("Tree"),
          formats: o!("Newick or Nexus"),
          extensions: vec_of_owned!["nwk", "newick", "tree", "tre", "nex", "nexus", "bz2", "xz", "zst", "gz"],
          list: false,
        },
        InputSlot {
          kind: InputKind::Metadata,
          need: InputNeed::Required,
          build_tree_role: None,
          label: o!("Metadata"),
          formats: o!("CSV, TSV or SSV table"),
          extensions: vec_of_owned!["csv", "tsv", "ssv", "bz2", "xz", "zst", "gz"],
          list: false,
        },
        InputSlot {
          kind: InputKind::Alignment,
          need: InputNeed::Recommended,
          build_tree_role: Some(BuildTreeRole::Source),
          label: o!("Alignment"),
          formats: o!("Aligned FASTA"),
          extensions: vec_of_owned!["fasta", "fa", "fas", "aln", "bz2", "xz", "zst", "gz"],
          list: true,
        },
        InputSlot {
          kind: InputKind::Annotation,
          need: InputNeed::Optional,
          build_tree_role: None,
          label: o!("Annotation"),
          formats: o!("GFF3"),
          extensions: vec_of_owned!["gff3", "gff", "bz2", "xz", "zst", "gz"],
          list: true,
        },
      ],
      settings.inputs
    );
  }

  #[test]
  fn test_setting_catalog_every_input_is_a_setting_of_its_command() {
    for command in offered_commands() {
      let settings = command_settings(command).unwrap();
      for input in &settings.inputs {
        let spec = settings
          .settings
          .iter()
          .find(|spec| spec.key == input.kind.setting())
          .unwrap_or_else(|| panic!("{command}: no setting `{}`", input.kind.setting()));
        assert_eq!(SettingRole::Input, spec.role, "{command}: {}", spec.key);
      }
    }
  }

  mod helpers {
    use crate::config::catalog::{SettingSpec, command_settings};
    use app_commands::command::AppCommand;

    pub(super) fn spec(command: AppCommand, key: &str) -> SettingSpec {
      command_settings(command)
        .unwrap()
        .settings
        .into_iter()
        .find(|spec| spec.key == key)
        .unwrap()
    }
  }
}
