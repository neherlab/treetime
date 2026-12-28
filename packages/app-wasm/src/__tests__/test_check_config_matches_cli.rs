#[cfg(test)]
mod tests {
  use crate::web_command::WebCommand;
  use helpers::{check_config_error, cli_error};
  use pretty_assertions::assert_eq;
  use rstest::rstest;

  #[rustfmt::skip]
  #[rstest]
  #[case::unknown_field(    WebCommand::Ancestral, "tree: t.nwk\ndefinitely_not_a_real_field: 1\n")]
  #[case::wrong_enum(       WebCommand::Ancestral, "tree: t.nwk\nmethod_anc: margnal\n")]
  #[case::wrong_type(       WebCommand::Timetree,  "clock_rate: fast\n")]
  #[case::duplicate_key(    WebCommand::Prune,     "tree: a.nwk\ntree: b.nwk\n")]
  #[case::missing_required( WebCommand::Clock,     "tree: t.nwk\n")]
  #[case::missing_tree(     WebCommand::Optimize,  "seed: 3\n")]
  #[trace]
  fn test_check_config_matches_cli_error(#[case] command: WebCommand, #[case] text: &str) {
    assert_eq!(cli_error(command, text), check_config_error(command, text));
  }

  mod helpers {
    use crate::check_config::{CheckConfigRequest, CheckConfigResponse, check_config};
    use crate::web_command::WebCommand;
    use app_cli::run::run_cli_args;
    use app_commands::json_value::SparseConfig;
    use std::fs;
    use tempfile::tempdir;
    use treetime::progress::NoopProgress;
    use treetime_utils::error::report_to_string;

    pub(super) fn cli_error(command: WebCommand, text: &str) -> String {
      let dir = tempdir().unwrap();
      let path = dir.path().join("config.yaml");
      fs::write(&path, text).unwrap();
      let argv = [
        "treetime".to_owned(),
        command.to_string(),
        "--config".to_owned(),
        path.to_string_lossy().into_owned(),
      ];
      match run_cli_args(argv, &NoopProgress, &NoopProgress) {
        Ok(()) => panic!("the CLI accepted the config"),
        Err(report) => report_to_string(&report),
      }
    }

    pub(super) fn check_config_error(command: WebCommand, text: &str) -> String {
      let response = check_config(&CheckConfigRequest {
        command,
        text: text.to_owned(),
        inputs: SparseConfig::default(),
        input_facts: None,
        replace_inputs: SparseConfig::default(),
      });
      match response {
        CheckConfigResponse::Valid { .. } => panic!("check-config accepted the config"),
        CheckConfigResponse::Invalid { message, causes, .. } => [vec![message], causes].concat().join(": "),
      }
    }
  }
}
