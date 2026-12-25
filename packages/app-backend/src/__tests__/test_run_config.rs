#[cfg(test)]
mod tests {
  use app_commands::command::AppCommand;
  use helpers::{ZIKA_METADATA, ZIKA_TREE, resolve};
  use pretty_assertions::assert_eq;
  use serde_json::json;
  use std::path::Path;

  #[test]
  fn test_run_config_hash_depends_on_input_contents_not_paths() {
    let relative = resolve(
      AppCommand::Clock,
      json!({ "tree": ZIKA_TREE, "metadata": ZIKA_METADATA }),
    );
    let absolute = resolve(
      AppCommand::Clock,
      json!({
        "tree": Path::new(ZIKA_TREE).canonicalize().unwrap(),
        "metadata": Path::new(ZIKA_METADATA).canonicalize().unwrap(),
      }),
    );
    let changed = resolve(
      AppCommand::Clock,
      json!({ "tree": ZIKA_TREE, "metadata": ZIKA_METADATA, "keep_root": true }),
    );
    assert_eq!(
      (true, true, false),
      (
        relative["config_hash"].is_string(),
        relative["config_hash"] == absolute["config_hash"],
        relative["config_hash"] == changed["config_hash"]
      )
    );
  }

  #[test]
  fn test_run_config_hash_is_absent_when_an_input_cannot_be_read() {
    let response = resolve(
      AppCommand::Clock,
      json!({ "tree": "missing.nwk", "metadata": ZIKA_METADATA }),
    );
    assert_eq!(
      (
        json!(null),
        json!(
          "When hashing the input of setting `tree`: When opening input 'missing.nwk': No such file or directory (os error 2)"
        )
      ),
      (response["config_hash"].clone(), response["config_hash_error"].clone())
    );
  }

  mod helpers {
    use crate::__tests__::test_support::tests::sparse;
    use crate::run_config::{RunConfigRequest, run_config};
    use app_commands::command::AppCommand;
    use serde_json::Value;
    use treetime_utils::io::json::to_json_value;

    pub(super) const ZIKA_TREE: &str = "../../data/zika/20/tree.nwk";

    pub(super) const ZIKA_METADATA: &str = "../../data/zika/20/metadata.tsv";

    pub(super) fn resolve(command: AppCommand, config: Value) -> Value {
      let response = run_config(
        &RunConfigRequest {
          command,
          config: sparse(config),
        },
        Box::new(|_config: &mut Value| Ok(())),
      );
      to_json_value(&response).unwrap()
    }
  }
}
