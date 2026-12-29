#[cfg(test)]
pub(crate) mod tests {
  use crate::command::{PreparedCommand, config_from_settings, prepare_document};
  use crate::web_command::WebCommand;
  use app_commands::command::CommandArgs;
  use app_commands::config::source::{ConfigSource, parse_config_document};
  use eyre::Report;
  use serde_json::Value;

  pub(crate) fn command_args(command: WebCommand, config: &Value) -> Result<CommandArgs, Report> {
    config_from_settings(command, config)?.args()
  }

  pub(crate) fn prepare_text(command: WebCommand, source_name: &str, text: &str) -> Result<PreparedCommand, Report> {
    let source = ConfigSource::new(source_name, text);
    let document = parse_config_document(&source, text)?;
    prepare_document(command, &source, document)
  }
}
