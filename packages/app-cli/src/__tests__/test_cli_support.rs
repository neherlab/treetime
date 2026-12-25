#[cfg(test)]
pub(crate) mod tests {
  pub(crate) mod helpers {
    use crate::cli::treetime_cli::TreetimeArgs;
    use clap::{Command, CommandFactory};

    pub(crate) const ROOT: &str = "treetime";

    pub(crate) fn treetime_command() -> Command {
      let mut command = TreetimeArgs::command();
      command.build();
      command
    }

    pub(crate) fn all_commands(root: &Command) -> Vec<(String, &Command)> {
      let mut commands = vec![(ROOT.to_owned(), root)];
      collect_subcommands_recursive(root, None, &mut commands);
      commands
    }

    fn collect_subcommands_recursive<'a>(
      command: &'a Command,
      prefix: Option<&str>,
      commands: &mut Vec<(String, &'a Command)>,
    ) {
      for sub in command.get_subcommands().filter(|sub| sub.get_name() != "help") {
        let path = prefix.map_or_else(
          || sub.get_name().to_owned(),
          |prefix| format!("{prefix} {}", sub.get_name()),
        );
        commands.push((path.clone(), sub));
        collect_subcommands_recursive(sub, Some(&path), commands);
      }
    }
  }
}
