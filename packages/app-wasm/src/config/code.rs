use crate::config::catalog::{CommandSettings, SettingRole, SettingSpec, command_settings};
use crate::web_command::WebCommand;
use app_commands::command::AppCommand;
use app_commands::config::directive::schema_directive;
use app_commands::config::settings::has_path;
use app_commands::yaml::yaml_text;
use clap::{Arg, ArgAction, Command};
use deser::Serialize;
use deser::adapters::As;
use deser_serde::Serde;
use eyre::Report;
use itertools::Itertools;
use schemars::JsonSchema;
use serde_json::{Map, Value};
use treetime_utils::io::json::{JsonPretty, json_write_str};
use treetime_utils::make_report;

const CONFIG_FILE: &str = "run.yaml";

pub fn config_code(command: WebCommand, config: &Map<String, Value>) -> Result<ConfigCode, Report> {
  let settings = command_settings(command)?;
  let cli = AppCommand::from(command).cli_command();
  let schema = AppCommand::from(command).config_schema();
  let inputs = settings
    .settings
    .iter()
    .filter(|spec| matches!(spec.role, SettingRole::Input | SettingRole::InputTemplate))
    .filter_map(|spec| Some((spec, config.get(&spec.key)?.clone())))
    .map(|(spec, value)| Ok((has_path(schema.as_value(), &spec.key, &value)?, (spec, value))))
    .filter_ok(|(given, _)| *given)
    .map_ok(|(_, input)| input)
    .collect::<Result<Vec<_>, Report>>()?;
  let changed = settings_of_role(&settings, config, SettingRole::Setting)
    .filter(|(spec, value)| Some(value) != spec.default_value.as_deref())
    .collect_vec();
  let outputs = settings_of_role(&settings, config, SettingRole::Output)
    .filter(|(_, value)| !value.is_null())
    .collect_vec();
  let groups = [
    (inputs.as_slice(), CodeLineKind::Input),
    (changed.as_slice(), CodeLineKind::Changed),
    (outputs.as_slice(), CodeLineKind::Output),
  ];

  let command_line = command_line(command, &cli, &groups)?;
  let yaml = yaml(command, &groups)?;
  Ok(ConfigCode {
    config_file: CONFIG_FILE.to_owned(),
    config_command: config_command(command),
    command_line_text: command_line_text(&command_line),
    yaml_text: format!("{}\n", yaml.iter().map(|line| &line.text).join("\n")),
    command_line,
    yaml,
  })
}

/// A command line and a YAML config that reproduce a configuration.
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize)]
pub struct ConfigCode {
  /// The command line, one flag per line.
  pub command_line: Vec<CodeLine>,
  /// The command line as a shell reads it, with a line continuation after every flag but the last.
  pub command_line_text: String,
  /// The YAML config, line by line.
  pub yaml: Vec<CodeLine>,
  /// The YAML config as a file holds it.
  pub yaml_text: String,
  /// Name to save the YAML config under.
  pub config_file: String,
  /// The command line that runs the saved YAML config.
  pub config_command: String,
}

fn settings_of_role<'a>(
  settings: &'a CommandSettings,
  config: &'a Map<String, Value>,
  role: SettingRole,
) -> impl Iterator<Item = (&'a SettingSpec, Value)> {
  settings
    .settings
    .iter()
    .filter(move |spec| spec.role == role)
    .filter_map(|spec| Some((spec, config.get(&spec.key)?.clone())))
}

fn command_line(
  command: WebCommand,
  cli: &Command,
  groups: &[(&[(&SettingSpec, Value)], CodeLineKind)],
) -> Result<Vec<CodeLine>, Report> {
  let mut lines = vec![CodeLine {
    text: format!("treetime {command}"),
    kind: CodeLineKind::Command,
  }];
  for &(settings, kind) in groups {
    for (spec, value) in settings {
      let arg = cli
        .get_arguments()
        .find(|arg| arg.get_long() == spec.flag.strip_prefix("--"))
        .ok_or_else(|| make_report!("setting `{}` has no command-line flag", spec.key))?;
      lines.push(match setting_tokens(arg, &spec.flag, value) {
        Some(tokens) => CodeLine {
          text: quote_tokens(&tokens)?,
          kind,
        },
        None => CodeLine {
          text: format!(
            "# {} = {} has no command-line form; use the YAML config",
            spec.key,
            json_write_str(&As::<_, Serde>::new(value), JsonPretty(false))?
          ),
          kind: CodeLineKind::Comment,
        },
      });
    }
  }
  Ok(lines)
}

pub fn setting_tokens(arg: &Arg, flag: &str, value: &Value) -> Option<Vec<String>> {
  if !arg.get_action().takes_values() {
    return (value == &Value::Bool(true)).then(|| vec![flag.to_owned()]);
  }
  match value {
    Value::Null => None,
    Value::Array(items) => list_tokens(arg, flag, items),
    _ => occurrence_tokens(arg, flag, vec![cli_value(value)]),
  }
}

fn command_line_text(lines: &[CodeLine]) -> String {
  lines
    .iter()
    .filter(|line| line.kind != CodeLineKind::Comment)
    .enumerate()
    .map(|(index, line)| {
      if index == 0 {
        line.text.clone()
      } else {
        format!("  {}", line.text)
      }
    })
    .join(" \\\n")
}

fn yaml(command: WebCommand, groups: &[(&[(&SettingSpec, Value)], CodeLineKind)]) -> Result<Vec<CodeLine>, Report> {
  let mut lines = vec![
    CodeLine {
      text: schema_directive(command.into()),
      kind: CodeLineKind::Comment,
    },
    CodeLine {
      text: format!("# {}", config_command(command)),
      kind: CodeLineKind::Comment,
    },
  ];
  for &(settings, kind) in groups {
    for (spec, value) in settings {
      lines.extend(yaml_entry(&spec.key, value, kind)?);
    }
  }
  Ok(lines)
}

fn config_command(command: WebCommand) -> String {
  format!("treetime {command} --config {CONFIG_FILE}")
}

fn yaml_entry(key: &str, value: &Value, kind: CodeLineKind) -> Result<Vec<CodeLine>, Report> {
  let text = yaml_text(key, value)?;
  Ok(
    text
      .lines()
      .map(|line| CodeLine {
        text: line.to_owned(),
        kind,
      })
      .collect(),
  )
}

/// One line of a command line or a YAML config.
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize)]
pub struct CodeLine {
  /// Text of the line.
  pub text: String,
  /// What the line sets.
  pub kind: CodeLineKind,
}

/// What a line of a command line or a YAML config sets.
#[derive(Clone, Copy, Debug, PartialEq, Eq, JsonSchema, Serialize)]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum CodeLineKind {
  /// The command.
  Command,
  /// An input file.
  Input,
  /// A setting that differs from its default.
  Changed,
  /// An output folder, output file, or output selection.
  Output,
  /// A comment.
  Comment,
}

fn list_tokens(arg: &Arg, flag: &str, items: &[Value]) -> Option<Vec<String>> {
  if items.is_empty() {
    return None;
  }
  let values = items.iter().map(cli_value).collect_vec();
  if let Some(delimiter) = arg.get_value_delimiter() {
    return occurrence_tokens(arg, flag, vec![values.join(&delimiter.to_string())]);
  }
  let (min, max) = arg
    .get_num_args()
    .map_or((1, 1), |range| (range.min_values(), range.max_values()));
  if max == usize::MAX || (min..=max).contains(&values.len()) {
    return occurrence_tokens(arg, flag, values);
  }
  if max == 0 || values.len() % max != 0 {
    return None;
  }
  values
    .chunks(max)
    .map(|chunk| occurrence_tokens(arg, flag, chunk.to_vec()))
    .collect::<Option<Vec<_>>>()
    .map(|occurrences| occurrences.concat())
}

fn occurrence_tokens(arg: &Arg, flag: &str, values: Vec<String>) -> Option<Vec<String>> {
  if !values.iter().any(|value| value.starts_with('-')) {
    return Some([vec![flag.to_owned()], values].concat());
  }
  let single_values_accumulate =
    matches!(arg.get_action(), ArgAction::Append) && arg.get_num_args().is_none_or(|range| range.min_values() <= 1);
  match values.as_slice() {
    [value] => Some(vec![format!("{flag}={value}")]),
    _ if single_values_accumulate => Some(values.iter().map(|value| format!("{flag}={value}")).collect()),
    _ => None,
  }
}

fn cli_value(value: &Value) -> String {
  match value {
    Value::String(text) => text.clone(),
    Value::Array(_) | Value::Object(_) | Value::Number(_) | Value::Bool(_) | Value::Null => value.to_string(),
  }
}

fn quote_tokens(tokens: &[String]) -> Result<String, Report> {
  tokens
    .iter()
    .map(|token| {
      shlex::try_quote(token)
        .map(|quoted| quoted.into_owned())
        .map_err(|err| make_report!("could not quote `{token}` for the shell: {err}"))
    })
    .collect::<Result<Vec<_>, Report>>()
    .map(|tokens| tokens.join(" "))
}
