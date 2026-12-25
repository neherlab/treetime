#[cfg(test)]
mod tests {
  use crate::commands::ancestral::args::TreetimeAncestralArgsRaw;
  use clap::Parser;
  use clap::error::ErrorKind;
  use pretty_assertions::assert_eq;

  #[test]
  fn test_output_args_newick_annotations_take_one_value() {
    let result = TreetimeAncestralArgsRaw::try_parse_from([
      "treetime",
      "--tree=/dev/null",
      "--output-tree-nwk=/tmp/my.nwk",
      "--newick-annotations=plain,beast",
    ]);
    assert_eq!(
      Err(ErrorKind::InvalidValue),
      result.map(|_| ()).map_err(|error| error.kind())
    );
  }

  #[test]
  fn test_output_args_rejects_out_of_command_selection_variant() {
    let result = TreetimeAncestralArgsRaw::try_parse_from([
      "treetime",
      "--tree=/dev/null",
      "--output-all=/tmp/out",
      "--output-selection=tracelog",
    ]);
    assert_eq!(
      Err(ErrorKind::InvalidValue),
      result.map(|_| ()).map_err(|error| error.kind())
    );
  }
}
