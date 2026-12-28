#[cfg(test)]
mod tests {
  use crate::command::{OutputAlignment, OutputFile, prepare_text, written_files};
  use crate::web_command::WebCommand;
  use app_output::output_plan::OutputSelection;
  use eyre::Report;
  use indoc::indoc;
  use pretty_assertions::assert_eq;
  use std::fs;
  use std::path::PathBuf;
  use tempfile::TempDir;

  #[test]
  fn test_written_files_lists_every_alignment_file_relative_to_the_working_folder() -> Result<(), Report> {
    let dir = TempDir::new()?;
    let text = indoc! {r#"
      tree: t.nwk
      alignment: [a.fasta, b.fasta]
      output_selection: [sequences, model]
    "#};
    let prepared = prepare_text(WebCommand::Ancestral, "config.yaml", text)?;
    let names = [
      "out/ancestral.1.auspice.json",
      "out/ancestral.1.sequences.fasta",
      "out/ancestral.2.auspice.json",
      "out/ancestral.2.sequences.fasta",
      "out/ancestral.model.json",
    ];
    fs::create_dir_all(dir.path().join("out"))?;
    for name in names {
      fs::write(dir.path().join(name), "")?;
    }

    let actual = written_files(
      &prepared.args.resolve_outputs()?,
      &[PathBuf::from("a.fasta"), PathBuf::from("b.fasta")],
      dir.path(),
    )?;

    let alignment = |number: usize, path: &str| {
      Some(OutputAlignment {
        number,
        path: PathBuf::from(path),
      })
    };
    let kinds = [
      (OutputSelection::Auspice, alignment(1, "a.fasta")),
      (OutputSelection::Sequences, alignment(1, "a.fasta")),
      (OutputSelection::Auspice, alignment(2, "b.fasta")),
      (OutputSelection::Sequences, alignment(2, "b.fasta")),
      (OutputSelection::Model, None),
    ];
    let expected = names
      .into_iter()
      .zip(kinds)
      .map(|(name, (kind, alignment))| OutputFile {
        path: PathBuf::from(name),
        kind,
        description: kind.description().to_owned(),
        alignment,
      })
      .collect::<Vec<_>>();
    assert_eq!(expected, actual);
    Ok(())
  }
}
