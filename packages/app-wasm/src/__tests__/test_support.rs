#[cfg(test)]
pub(crate) mod tests {
  use crate::command::config_from_settings;
  use crate::web_command::WebCommand;
  use app_commands::command::CommandArgs;
  use eyre::Report;
  use serde_json::Value;

  pub(crate) fn command_args(command: WebCommand, config: &Value) -> Result<CommandArgs, Report> {
    config_from_settings(command, config)?.args()
  }
}
