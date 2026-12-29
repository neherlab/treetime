#[cfg(test)]
mod tests {
  use crate::__tests__::test_support::tests::prepare_text;
  use crate::web_command::WebCommand;
  use app_commands::config::source::{ConfigProblem, InvalidConfig};
  use pretty_assertions::assert_eq;
  use rstest::rstest;

  #[rustfmt::skip]
  #[rstest]
  #[case::keep_root_and_reroot(  WebCommand::Clock,    "keep_root: true\nreroot: min-dev\n",             "config::conflict",    "`keep_root` cannot be used together with `reroot`")]
  #[case::optimize_outgroup(     WebCommand::Optimize, "reroot: min-dev\noutgroup: [A]\n",               "config::conflict",    "`outgroup` cannot be used together with `reroot`")]
  #[case::relax_with_one_value(  WebCommand::Timetree, "relax: [1.0]\n",                                 "config::value-count", "`relax` has 1 value, but `--relax` takes 2 values each time it is given")]
  #[case::relax_with_three_values(WebCommand::Timetree, "relax: [1.0, 0.0, 2.0]\n",                     "config::value-count", "`relax` has 3 values, but `--relax` takes 2 values each time it is given")]
  #[trace]
  fn test_cli_rules_reject_what_the_command_line_rejects(
    #[case] command: WebCommand,
    #[case] text: &str,
    #[case] code: &str,
    #[case] message: &str,
  ) {
    let report = prepare_text(command, "config.yaml", text).err().unwrap();
    let invalid = report.downcast_ref::<InvalidConfig>().unwrap();
    assert_eq!(
      vec![(code, message)],
      invalid
        .problems
        .iter()
        .map(|problem: &ConfigProblem| (problem.code.as_str(), problem.message.as_str()))
        .collect::<Vec<_>>()
    );
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::coalescent_number(        WebCommand::Timetree, "tree: t.nwk\nmetadata: m.tsv\nalignment: [a.fasta]\ncoalescent: 0.01\n")]
  #[case::coalescent_time(          WebCommand::Timetree, "tree: t.nwk\nmetadata: m.tsv\nalignment: [a.fasta]\ncoalescent: 10y\n")]
  #[case::coalescent_option(        WebCommand::Timetree, "tree: t.nwk\nmetadata: m.tsv\nalignment: [a.fasta]\ncoalescent: skyline\n")]
  #[case::keep_root_alone(          WebCommand::Timetree, "tree: t.nwk\nmetadata: m.tsv\nalignment: [a.fasta]\nkeep_root: true\n")]
  #[case::keep_root_with_default_root(WebCommand::Clock,  "tree: t.nwk\nmetadata: m.tsv\nkeep_root: true\n")]
  #[case::relax_with_two_values(    WebCommand::Timetree, "tree: t.nwk\nmetadata: m.tsv\nalignment: [a.fasta]\nrelax: [1.0, 0.0]\n")]
  #[case::relax_twice(              WebCommand::Timetree, "tree: t.nwk\nmetadata: m.tsv\nalignment: [a.fasta]\nrelax: [1.0, 0.0, 2.0, 0.5]\n")]
  #[case::empty_relax(              WebCommand::Timetree, "tree: t.nwk\nmetadata: m.tsv\nalignment: [a.fasta]\nrelax: []\n")]
  #[case::list_setting(             WebCommand::Clock,    "tree: t.nwk\nmetadata: m.tsv\nmetadata_id_columns: [strain, name, id]\n")]
  #[trace]
  fn test_cli_rules_accept_what_the_command_line_accepts(#[case] command: WebCommand, #[case] text: &str) {
    let error = prepare_text(command, "config.yaml", text)
      .err()
      .map(|report| format!("{report:#}"));
    assert_eq!(None, error);
  }
}
