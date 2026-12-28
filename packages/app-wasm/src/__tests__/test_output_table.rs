#[cfg(test)]
mod tests {
  use crate::output_table::output_table;
  use crate::web_command::WebCommand;
  use app_output::command_outputs::CommandKind;
  use app_output::output_plan::OutputSelection;
  use itertools::Itertools;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use std::collections::BTreeSet;

  #[rustfmt::skip]
  #[rstest]
  #[case::timetree( WebCommand::Timetree,  CommandKind::Timetree)]
  #[case::ancestral(WebCommand::Ancestral, CommandKind::Ancestral)]
  #[case::clock(    WebCommand::Clock,     CommandKind::Clock)]
  #[case::optimize( WebCommand::Optimize,  CommandKind::Optimize)]
  #[case::prune(    WebCommand::Prune,     CommandKind::Prune)]
  #[case::build(    WebCommand::Build,     CommandKind::Build)]
  #[trace]
  fn test_output_table_reads_only_outputs_the_command_writes(#[case] command: WebCommand, #[case] kind: CommandKind) {
    let writable: BTreeSet<OutputSelection> = kind.outputs().iter().map(|&(selection, _)| selection).collect();
    let unwritable = output_table(command)
      .read()
      .filter(|selection| !writable.contains(selection))
      .collect_vec();
    assert_eq!(Vec::<OutputSelection>::new(), unwritable);
  }
}
