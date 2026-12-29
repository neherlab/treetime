#[cfg(test)]
mod tests {
  use crate::__tests__::test_support::tests::prepare_text;
  use crate::command::{OutputAlignment, OutputFile, written_files};
  use crate::web_command::WebCommand;
  use app_output::output_plan::OutputSelection;
  use eyre::Report;
  use indoc::{formatdoc, indoc};
  use pretty_assertions::assert_eq;
  use rstest::rstest;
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

    let actual = written_files(&prepared.args, dir.path())?;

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

  #[rustfmt::skip]
  #[rstest]
  #[case::selected_cdses( "cds_selection: [F, G]")]
  #[case::annotated_cdses("")]
  #[trace]
  fn test_written_files_lists_each_translation_of_a_template_with_repeated_placeholders(
    #[case] selection: &str,
  ) -> Result<(), Report> {
    let dir = TempDir::new()?;
    let annotation = dir.path().join("a.gff");
    fs::write(&annotation, "")?;
    let text = formatdoc! {r#"
      tree: t.nwk
      alignment: [{{ path: a.fasta, annotation: '{annotation}' }}]
      translations: aa/{{cds}}.fasta
      output_translations: out/{{cds}}-{{cds}}.fasta
      {selection}
    "#, annotation = annotation.display()};
    let prepared = prepare_text(WebCommand::Ancestral, "config.yaml", &text)?;
    fs::create_dir_all(dir.path().join("out"))?;
    for name in ["out/F-F.fasta", "out/G-G.fasta", "out/F-G.fasta", "out/F.fasta"] {
      fs::write(dir.path().join(name), "")?;
    }

    let actual = written_files(&prepared.args, dir.path())?
      .into_iter()
      .filter(|file| file.kind == OutputSelection::Translations)
      .map(|file| file.path)
      .collect::<Vec<_>>();

    assert_eq!(vec![PathBuf::from("out/F-F.fasta"), PathBuf::from("out/G-G.fasta")], actual);
    Ok(())
  }
}
