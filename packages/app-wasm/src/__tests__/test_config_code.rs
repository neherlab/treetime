#[cfg(test)]
mod tests {
  use crate::config::catalog::{SettingRole, command_settings};
  use crate::config::code::{CodeLineKind, config_code};
  use crate::web_command::WebCommand;
  use app_commands::command::AppCommand;
  use helpers::{changed_value, changed_with_requirements, load_yaml, parse_command_line};
  use indoc::indoc;
  use pretty_assertions::assert_eq;
  use serde_json::{Value, json};
  use strum::IntoEnumIterator;

  #[test]
  fn test_config_code_command_line_of_each_setting_parses_back_to_the_same_config() {
    for command in WebCommand::iter() {
      let defaults = AppCommand::from(command).default_config().unwrap();
      let specs = command_settings(command).unwrap().settings;
      for spec in &specs {
        if spec.role == SettingRole::Output {
          continue;
        }
        let mut config = defaults.clone();
        let value = changed_value(spec);
        config.extend(changed_with_requirements(command, &specs, spec));
        let code = config_code(command, &config).unwrap();
        assert!(
          code.command_line.iter().all(|line| line.kind != CodeLineKind::Comment),
          "{command}: `{}` = {value} has no command-line form",
          spec.key
        );
        assert_eq!(
          Value::Object(config),
          Value::Object(parse_command_line(command, &code.command_line_text)),
          "{command}: `{}` = {value}\n{}",
          spec.key,
          code.command_line_text
        );
      }
    }
  }

  #[test]
  fn test_config_code_writes_a_nested_alignment_item_as_one_flag_and_nested_yaml() {
    let mut config = AppCommand::from(WebCommand::Ancestral).default_config().unwrap();
    config.extend(
      json!({
        "tree": "t.nwk",
        "alignment": [{
          "path": "a.fasta",
          "partitions": [
            { "name": "cp3", "sites": ["103-1600\\3"], "model": "hky85", "model_params": ["kappa=4"] },
            { "name": "rest" },
          ],
        }],
      })
      .as_object()
      .unwrap()
      .clone(),
    );
    let code = config_code(WebCommand::Ancestral, &config).unwrap();
    assert_eq!(
      (
        indoc! {r#"
          treetime ancestral \
            --alignment "{\"path\":\"a.fasta\",\"partitions\":[{\"name\":\"cp3\",\"sites\":[\"103-1600\\\\3\"],\"model\":\"hky85\",\"model_params\":[\"kappa=4\"]},{\"name\":\"rest\"}]}" \
            --tree t.nwk"#}
        .to_owned(),
        indoc! {r#"
          # yaml-language-server: $schema=https://raw.githubusercontent.com/neherlab/treetime/rust/packages/schemas/input-config-ancestral.schema.json
          # treetime ancestral --config run.yaml
          alignment:
            - path: "a.fasta"
              partitions:
                - name: "cp3"
                  sites:
                    - "103-1600\\3"
                  model: "hky85"
                  model_params:
                    - "kappa=4"
                - name: "rest"
          tree: "t.nwk"
        "#}
        .to_owned(),
      ),
      (code.command_line_text.clone(), code.yaml_text.clone())
    );
    assert_eq!(
      Value::Object(config.clone()),
      Value::Object(parse_command_line(WebCommand::Ancestral, &code.command_line_text))
    );
    assert_eq!(Value::Object(config), load_yaml(WebCommand::Ancestral, &code.yaml_text));
  }

  #[test]
  fn test_config_code_empty_list_has_no_command_line_form() {
    let mut config = AppCommand::from(WebCommand::Clock).default_config().unwrap();
    config.insert("metadata_id_columns".to_owned(), json!([]));
    let code = config_code(WebCommand::Clock, &config).unwrap();
    assert_eq!(
      (
        "# metadata_id_columns = [] has no command-line form; use the YAML config",
        CodeLineKind::Comment,
        "metadata_id_columns: []"
      ),
      (
        code.command_line[1].text.as_str(),
        code.command_line[1].kind,
        code.yaml[2].text.as_str()
      )
    );
  }

  #[test]
  fn test_config_code_yaml_of_each_setting_loads_back_to_the_same_config() {
    for command in WebCommand::iter() {
      let defaults = AppCommand::from(command).default_config().unwrap();
      let specs = command_settings(command).unwrap().settings;
      for spec in &specs {
        if spec.role == SettingRole::Output {
          continue;
        }
        let mut config = defaults.clone();
        config.extend(changed_with_requirements(command, &specs, spec));
        let code = config_code(command, &config).unwrap();
        assert_eq!(
          Value::Object(config),
          load_yaml(command, &code.yaml_text),
          "{command}: `{}`\n{}",
          spec.key,
          code.yaml_text
        );
      }
    }
  }

  mod helpers {
    use crate::config::catalog::{ListItemKind, SettingKind, SettingRole, SettingSpec};
    use crate::web_command::WebCommand;
    use app_commands::command::AppCommand;
    use app_commands::commands::ancestral::args::TreetimeAncestralArgsRaw;
    use app_commands::commands::build::args::TreetimeBuildArgsRaw;
    use app_commands::commands::clock::args::TreetimeClockArgsRaw;
    use app_commands::commands::optimize::args::TreetimeOptimizeArgsRaw;
    use app_commands::commands::prune::args::TreetimePruneArgsRaw;
    use app_commands::commands::timetree::args::TreetimeTimetreeArgsRaw;
    use app_commands::config::load::load_config_document;
    use app_commands::config::source::ConfigSource;
    use clap::FromArgMatches;
    use deser::Serialize;
    use itertools::Itertools;
    use serde_json::{Map, Value, json};
    use treetime_utils::io::json::to_json_value;

    fn default_of(spec: &SettingSpec) -> Option<&Value> {
      spec.default_value.as_deref()
    }

    pub(super) fn changed_value(spec: &SettingSpec) -> Value {
      match (spec.role, spec.kind) {
        (SettingRole::Input | SettingRole::InputTemplate, SettingKind::List | SettingKind::AlignmentItems) => {
          json!(["a b.fasta", "c.fasta"])
        },
        (SettingRole::Input | SettingRole::InputTemplate, _) => json!("my data/file one.txt"),
        (_, SettingKind::Switch) => json!(true),
        (_, SettingKind::Enum) => spec
          .options
          .iter()
          .map(|option| json!(option.value))
          .find(|value| Some(value) != default_of(spec))
          .unwrap(),
        (_, SettingKind::EnumOrText | SettingKind::Records) => {
          spec.examples.first().map(|example| example.0.clone()).unwrap()
        },
        (_, SettingKind::EnumList) => json!(
          spec
            .options
            .iter()
            .map(|option| option.value.clone())
            .filter(|value| value != "All")
            .take(2)
            .collect::<Vec<_>>()
        ),
        (_, SettingKind::Integer) => {
          let changed = json!(default_of(spec).and_then(Value::as_u64).unwrap_or(0) + 3);
          let below_minimum = changed
            .as_f64()
            .zip(spec.minimum)
            .is_some_and(|(changed, minimum)| changed < minimum);
          if below_minimum {
            spec.examples.first().map(|example| example.0.clone()).unwrap()
          } else {
            changed
          }
        },
        (_, SettingKind::Number) => json!(default_of(spec).and_then(Value::as_f64).unwrap_or(0.0) + 0.5),
        (_, SettingKind::Text) => json!("x"),
        (_, SettingKind::AlignmentItems) => json!(["x.fasta"]),
        (_, SettingKind::SharedParams) => json!([{"partitions": ["a", "b"], "params": ["frequencies"]}]),
        (_, SettingKind::TreeBuilderParams) => json!({"native-parsimony": {"spr_rounds": 5}}),
        (_, SettingKind::Object | SettingKind::Variants) => {
          panic!("`{}` is a field kind, not a setting kind", spec.key)
        },
        (_, SettingKind::List) => match spec.item_kind {
          ListItemKind::String => json!(["x", "y"]),
          ListItemKind::Number => json!([1.5, 2.5]),
          ListItemKind::Integer => json!([1, 2]),
        },
      }
    }

    pub(super) fn changed_with_requirements(
      command: WebCommand,
      specs: &[SettingSpec],
      spec: &SettingSpec,
    ) -> Vec<(String, Value)> {
      let requirements = AppCommand::from(command).requirements();
      let mut keys = vec![spec.key.as_str()];
      let mut index = 0;
      while let Some(key) = keys.get(index).copied() {
        let required = requirements
          .iter()
          .filter(|requirement| requirement.setting == key && !keys.contains(&requirement.requires))
          .map(|requirement| requirement.requires)
          .collect_vec();
        keys.extend(required);
        index += 1;
      }
      keys
        .iter()
        .rev()
        .filter_map(|key| specs.iter().find(|other| other.key == *key))
        .map(|spec| (spec.key.clone(), changed_value(spec)))
        .collect()
    }

    pub(super) fn parse_command_line(command: WebCommand, text: &str) -> Map<String, Value> {
      let words = shlex::split(&text.replace("\\\n", " ")).unwrap();
      let argv = words.into_iter().skip(1).collect::<Vec<_>>();
      let matches = AppCommand::from(command)
        .cli_command()
        .try_get_matches_from(argv)
        .unwrap();
      match command {
        WebCommand::Timetree => settings(&TreetimeTimetreeArgsRaw::from_arg_matches(&matches).unwrap()),
        WebCommand::Optimize => settings(&TreetimeOptimizeArgsRaw::from_arg_matches(&matches).unwrap()),
        WebCommand::Prune => settings(&TreetimePruneArgsRaw::from_arg_matches(&matches).unwrap()),
        WebCommand::Ancestral => settings(&TreetimeAncestralArgsRaw::from_arg_matches(&matches).unwrap()),
        WebCommand::Clock => settings(&TreetimeClockArgsRaw::from_arg_matches(&matches).unwrap()),
        WebCommand::Build => settings(&TreetimeBuildArgsRaw::from_arg_matches(&matches).unwrap()),
      }
    }

    pub(super) fn load_yaml(command: WebCommand, text: &str) -> Value {
      let source = ConfigSource::new("run.yaml", text);
      match command {
        WebCommand::Timetree => load_config_document::<TreetimeTimetreeArgsRaw>(&source, text, None),
        WebCommand::Optimize => load_config_document::<TreetimeOptimizeArgsRaw>(&source, text, None),
        WebCommand::Prune => load_config_document::<TreetimePruneArgsRaw>(&source, text, None),
        WebCommand::Ancestral => load_config_document::<TreetimeAncestralArgsRaw>(&source, text, None),
        WebCommand::Clock => load_config_document::<TreetimeClockArgsRaw>(&source, text, None),
        WebCommand::Build => load_config_document::<TreetimeBuildArgsRaw>(&source, text, None),
      }
      .unwrap()
    }

    fn settings(raw: &impl Serialize) -> Map<String, Value> {
      to_json_value(&raw).unwrap().as_object().unwrap().clone()
    }
  }
}
