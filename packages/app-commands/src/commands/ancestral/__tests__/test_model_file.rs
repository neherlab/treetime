#[cfg(test)]
mod tests {
  use crate::commands::ancestral::model_file::read_model_file;
  use eyre::Report;
  use helpers::{
    Outputs, ancestral, base_document, changed_document, dengue_input, fasta_sequences, reconstruction_log_lh,
    run_ancestral, timetree,
  };
  use itertools::Itertools;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use serde_json::{Value, json};
  use std::fs;
  use tempfile::tempdir;
  use treetime::gtr::get_gtr::{ModelOutput, ShareGroupOutput};
  use treetime::gtr::shared_params::SharedParam;
  use treetime_io::nwk::nwk_read_file;
  use treetime_utils::assert_error;
  use treetime_utils::io::json::json_read_file;

  #[rustfmt::skip]
  #[rstest]
  #[case::dense(     "dense",  None       )]
  #[case::sparse(    "sparse", None       )]
  #[case::cds_preset("dense",  Some("cds"))]
  #[trace]
  fn test_model_file_reproduces_the_run_that_wrote_it(
    #[case] representation: &str,
    #[case] preset: Option<&str>,
  ) -> Result<(), Report> {
    let dir = tempdir()?;
    let first = Outputs::new(dir.path(), "first");
    let second = Outputs::new(dir.path(), "second");
    let representation = format!("--representation={representation}");
    let (first_input, second_input) = match preset {
      None => (vec![], vec![]),
      Some(preset) => (dengue_input(Some(preset)), dengue_input(None)),
    };
    let first_flags = first_input.iter().map(String::as_str).chain([representation.as_str()]).collect_vec();
    ancestral(&first, &first_flags)?;

    let model_file = format!("--model-file={}", first.model.display());
    let second_flags = second_input
      .iter()
      .map(String::as_str)
      .chain([representation.as_str(), model_file.as_str()])
      .collect_vec();
    ancestral(&second, &second_flags)?;

    assert_eq!(fs::read_to_string(&first.sequences)?, fs::read_to_string(&second.sequences)?);
    assert_eq!(fs::read_to_string(&first.node_data)?, fs::read_to_string(&second.node_data)?);
    assert_eq!(fs::read_to_string(&first.model)?, fs::read_to_string(&second.model)?);
    Ok(())
  }

  #[test]
  fn test_model_file_keeps_two_share_groups_through_a_read_and_a_write() -> Result<(), Report> {
    let dir = tempdir()?;
    let first = Outputs::new(dir.path(), "first");
    let second = Outputs::new(dir.path(), "second");
    ancestral(
      &first,
      &[
        &format!(
          "--alignment={{path: '{}', partitions: [{{name: a, sites: ['1-350']}}, {{name: b, sites: ['351-700']}}, {{name: c, sites: ['701-1050']}}, {{name: d}}]}}",
          first.alignment.display()
        ),
        "--shared-params={partitions: [a, b], params: [exchange-rates, frequencies]}",
        "--shared-params={partitions: [c, d], params: [frequencies]}",
      ],
    )?;

    ancestral(&second, &[&format!("--model-file={}", first.model.display())])?;

    let written: ModelOutput = json_read_file(&first.model)?;
    let expected = Some(vec![
      ShareGroupOutput {
        partitions: vec![1, 2],
        params: vec![SharedParam::ExchangeRates, SharedParam::Frequencies],
      },
      ShareGroupOutput {
        partitions: vec![3, 4],
        params: vec![SharedParam::Frequencies],
      },
    ]);
    assert_eq!(
      expected, written.shared_params,
      "W4.4: the document records each group by partition numbers"
    );
    assert_eq!(fs::read_to_string(&first.model)?, fs::read_to_string(&second.model)?);
    Ok(())
  }

  #[test]
  fn test_model_file_of_timetree_reconstructs_its_time_tree_through_files() -> Result<(), Report> {
    let dir = tempdir()?;
    let run = timetree(dir.path())?;
    let reuse = Outputs::new(dir.path(), "reuse");

    ancestral(
      &reuse,
      &[
        &format!("--tree={}", run.tree.display()),
        &format!("--model-file={}", run.model.display()),
        "--branch-length-unit=years",
      ],
    )?;

    assert_eq!(fasta_sequences(&run.sequences)?, fasta_sequences(&reuse.sequences)?);
    let document = read_model_file(&run.model, None)?;
    let tree = nwk_read_file(&run.tree)?;
    let dated = run.node_dates_tree(&tree)?;
    assert_eq!(
      reconstruction_log_lh(&document, &tree, &dated)?.to_bits(),
      reconstruction_log_lh(&document, &tree, &tree.branch_lengths)?.to_bits(),
      "the time tree file carries the exact differences of the node dates, so the reconstruction is bit-equal"
    );
    Ok(())
  }

  #[test]
  fn test_model_file_written_from_a_model_file_keeps_its_unit_and_clock() -> Result<(), Report> {
    let dir = tempdir()?;
    let run = timetree(dir.path())?;
    let first = Outputs::new(dir.path(), "first");
    let second = Outputs::new(dir.path(), "second");
    let tree = format!("--tree={}", run.tree.display());
    ancestral(
      &first,
      &[
        &tree,
        &format!("--model-file={}", run.model.display()),
        "--branch-length-unit=years",
      ],
    )?;

    ancestral(
      &second,
      &[
        &tree,
        &format!("--model-file={}", first.model.display()),
        "--branch-length-unit=years",
      ],
    )?;

    let timetree_document: ModelOutput = json_read_file(&run.model)?;
    let chained_document: ModelOutput = json_read_file(&first.model)?;
    assert_eq!(
      (timetree_document.branch_length_unit, timetree_document.clock),
      (chained_document.branch_length_unit, chained_document.clock)
    );
    assert_eq!(fasta_sequences(&first.sequences)?, fasta_sequences(&second.sequences)?);
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::relaxed_clock(     &[("/clock", json!({"rate": 0.004, "relaxed": true}))], &["--branch-length-unit=years"],
    "The model document comes from a run with a relaxed clock, whose branches have rate multipliers that the document does not hold, so its clock rate does not convert a tree in years into substitutions per site: use the divergence tree of that run (`--output-divergence-tree-nwk`) with --branch-length-unit substitutions-per-site")]
  #[case::units_without_clock(&[("/clock", Value::Null)],                                  &["--branch-length-unit=years"],
    "The tree is in years (--branch-length-unit), but the model document applies its rates `mu` per unit of substitutions-per-site: --model-file converts only a tree in years into substitutions per site, with the clock rate of a model document from timetree")]
  #[case::alignment_count(   &[("/alignments", json!([{"alignment": 1, "path": "a.fasta", "sites": 1407}, {"alignment": 2, "path": "b.fasta", "sites": 1407}]))], &[],
    "The model document describes 2 alignments, but the run has 1 --alignment file: give the alignments of the run that wrote the document, in the same order")]
  #[case::site_count(        &[("/alignments/0/sites", json!(1400))],                     &[],
    "--alignment file 1 has 1407 sites, but the model document describes alignment 1 ('ALIGNMENT') with 1400 sites")]
  #[case::uncovered_sites(   &[("/models/0/site_ranges", json!(["1-1400"])), ("/models/0/sites", json!(1400))], &[],
    "The site ranges of the model document do not fit the --alignment files: alignment 1: no partition rule selects 7 sites, the first at 1401: add a rule for them, or a rule without selecting keys, which takes the remaining sites")]
  #[case::parsimony(         &[],                                                          &["--method-anc=parsimony"],
    "--model-file applies only with --method-anc marginal: parsimony reconstruction uses no substitution model")]
  #[trace]
  fn test_model_file_rejects_a_document_that_does_not_fit_the_run(
    #[case] changes: &[(&str, Value)],
    #[case] flags: &[&str],
    #[case] expected: &str,
  ) -> Result<(), Report> {
    let dir = tempdir()?;
    let document = changed_document(&base_document(dir.path())?, changes)?;
    let changed = Outputs::new(dir.path(), "changed");

    let result = run_ancestral(&changed, &document, flags);

    assert_error!(result, expected.replace("ALIGNMENT", &changed.alignment.display().to_string()));
    Ok(())
  }

  mod helpers {
    use crate::__tests__::test_support::tests::project_root;
    use crate::commands::ancestral::args::{TreetimeAncestralArgs, TreetimeAncestralArgsRaw, ancestral_params};
    use crate::commands::ancestral::model_file::reconstruction_branch_lengths;
    use crate::commands::ancestral::run::run_ancestral_reconstruction;
    use crate::commands::shared::sequence_inputs::{SequenceSources, ancestral_input};
    use crate::commands::timetree::args::{TreetimeTimetreeArgs, TreetimeTimetreeArgsRaw};
    use crate::commands::timetree::run::run_timetree_estimation;
    use clap::Parser;
    use eyre::Report;
    use itertools::Itertools;
    use serde_json::Value;
    use std::collections::BTreeMap;
    use std::fs;
    use std::path::{Path, PathBuf};
    use std::sync::Arc;
    use treetime::alphabet::alphabet::Alphabet;
    use treetime::ancestral::pipeline;
    use treetime::cancel::NoopCancel;
    use treetime::gtr::get_gtr::BranchLengthUnit;
    use treetime::gtr::model_document::DocumentModels;
    use treetime::partition::split::SequenceInput;
    use treetime::progress::NoopProgress;
    use treetime_graph::key_map::EdgeMap;
    use treetime_io::fasta::fasta_read_file;
    use treetime_io::nwk::NwkParse;
    use treetime_utils::io::json::json_value_read_file;
    use treetime_utils::make_report;

    pub(super) struct Outputs {
      pub(super) alignment: PathBuf,
      pub(super) model: PathBuf,
      pub(super) sequences: PathBuf,
      pub(super) node_data: PathBuf,
    }

    impl Outputs {
      pub(super) fn new(dir: &Path, name: &str) -> Self {
        Self {
          alignment: flu20().join("aln.fasta.xz"),
          model: dir.join(format!("{name}.model.json")),
          sequences: dir.join(format!("{name}.sequences.fasta")),
          node_data: dir.join(format!("{name}.node-data.json")),
        }
      }
    }

    pub(super) fn ancestral(outputs: &Outputs, flags: &[&str]) -> Result<(), Report> {
      let tree = format!("--tree={}", flu20().join("tree.nwk").display());
      let mut argv = vec!["ancestral".to_owned()];
      if !flags.iter().any(|flag| flag.starts_with("--tree=")) {
        argv.push(tree);
      }
      if !flags.iter().any(|flag| flag.starts_with("--alignment=")) {
        argv.push(format!("--alignment={}", outputs.alignment.display()));
      }
      argv.extend([
        format!("--output-model={}", outputs.model.display()),
        format!("--output-sequences={}", outputs.sequences.display()),
        format!("--output-node-data={}", outputs.node_data.display()),
      ]);
      argv.extend(flags.iter().map(|flag| (*flag).to_owned()));
      let args = TreetimeAncestralArgs::try_from(TreetimeAncestralArgsRaw::try_parse_from(argv)?)?;
      run_ancestral_reconstruction(&args, &NoopCancel, &NoopProgress, &NoopProgress)
    }

    pub(super) fn run_ancestral(outputs: &Outputs, document: &Path, flags: &[&str]) -> Result<(), Report> {
      let model_file = format!("--model-file={}", document.display());
      let flags = flags.iter().copied().chain([model_file.as_str()]).collect_vec();
      ancestral(outputs, &flags)
    }

    pub(super) fn base_document(dir: &Path) -> Result<PathBuf, Report> {
      let base = Outputs::new(dir, "base");
      ancestral(&base, &[])?;
      let mut document = json_value_read_file(&base.model)?;
      if let Some(document) = document.as_object_mut() {
        document.insert("clock".to_owned(), serde_json::json!({"rate": 0.004, "relaxed": false}));
      }
      fs::write(&base.model, document.to_string())?;
      Ok(base.model)
    }

    pub(super) fn changed_document(document: &Path, changes: &[(&str, Value)]) -> Result<PathBuf, Report> {
      let mut changed = json_value_read_file(document)?;
      for (pointer, value) in changes {
        let field = changed
          .pointer_mut(pointer)
          .ok_or_else(|| make_report!("The model document has no field {pointer}"))?;
        *field = value.clone();
      }
      let path = document.with_file_name("changed-document.json");
      fs::write(&path, changed.to_string())?;
      Ok(path)
    }

    pub(super) struct TimetreeRun {
      pub(super) tree: PathBuf,
      pub(super) model: PathBuf,
      pub(super) sequences: PathBuf,
      node_data: PathBuf,
    }

    impl TimetreeRun {
      pub(super) fn node_dates_tree(&self, tree: &NwkParse) -> Result<EdgeMap<Option<f64>>, Report> {
        let node_data = json_value_read_file(&self.node_data)?;
        let date = |key| -> Result<f64, Report> {
          let name = &tree.names[key];
          node_data["nodes"][name]["numdate"]
            .as_f64()
            .ok_or_else(|| make_report!("Node '{name}' has no numdate"))
        };
        tree
          .graph
          .get_edges()
          .map(|edge| Ok((edge.key(), Some(date(edge.target())? - date(edge.source())?))))
          .collect()
      }
    }

    pub(super) fn timetree(dir: &Path) -> Result<TimetreeRun, Report> {
      let run = TimetreeRun {
        tree: dir.join("timetree.nwk"),
        model: dir.join("timetree.model.json"),
        sequences: dir.join("timetree.sequences.fasta"),
        node_data: dir.join("timetree.node-data.json"),
      };
      let data = flu20();
      let argv = [
        "timetree".to_owned(),
        format!("--tree={}", data.join("tree.nwk").display()),
        format!("--alignment={}", data.join("aln.fasta.xz").display()),
        format!("--metadata={}", data.join("metadata.tsv").display()),
        "--confidence".to_owned(),
        "--max-iter=2".to_owned(),
        "--seed=7".to_owned(),
        format!("--output-tree-nwk={}", run.tree.display()),
        format!("--output-model={}", run.model.display()),
        format!("--output-sequences={}", run.sequences.display()),
        format!("--output-node-data={}", run.node_data.display()),
      ];
      let args = TreetimeTimetreeArgs::try_from(TreetimeTimetreeArgsRaw::try_parse_from(argv)?)?;
      run_timetree_estimation(&args, &NoopCancel, &NoopProgress, &NoopProgress)?;
      Ok(run)
    }

    pub(super) fn fasta_sequences(path: &Path) -> Result<BTreeMap<String, String>, Report> {
      Ok(
        fasta_read_file(path, &Alphabet::default())?
          .into_iter()
          .map(|record| (record.seq_name, record.seq.to_string()))
          .collect(),
      )
    }

    pub(super) fn reconstruction_log_lh(
      document: &Arc<DocumentModels>,
      tree: &NwkParse,
      lengths: &EdgeMap<Option<f64>>,
    ) -> Result<f64, Report> {
      let args = TreetimeAncestralArgs::try_from(TreetimeAncestralArgsRaw::try_parse_from([
        "ancestral".to_owned(),
        format!("--tree={}", flu20().join("tree.nwk").display()),
        format!("--alignment={}", flu20().join("aln.fasta.xz").display()),
      ])?)?;
      let SequenceSources {
        alignments,
        partitions,
        share_groups,
      } = {
        let sequences = args.sequences.with_document(document);
        sequences.read_partitions(
          sequences.read_records()?,
          None,
          &args.model,
          &tree.graph,
          &tree.names,
          &NoopProgress,
        )?
      };
      let sequences = SequenceInput {
        alignments: alignments.into_iter().map(|alignment| alignment.source).collect(),
        partitions,
        share_groups,
      };
      let lengths = reconstruction_branch_lengths(Some(document), BranchLengthUnit::Years, lengths)?;
      let input = ancestral_input(tree.graph.clone(), lengths, sequences, None);
      let output = pipeline::run(
        &ancestral_params(&args, 0),
        input,
        None,
        &NoopCancel,
        &NoopProgress,
        &NoopProgress,
      )
      .map_err(|error| error.into_report())?;
      let [partition] = output.partitions.as_slice() else {
        return Err(make_report!("one alignment gives one partition"));
      };
      partition
        .log_lh
        .map(|log_lh| log_lh.value())
        .ok_or_else(|| make_report!("a marginal reconstruction reports its log-likelihood"))
    }

    pub(super) fn dengue_input(preset: Option<&str>) -> Vec<String> {
      let data = project_root().join("data/dengue/20");
      let alignment = data.join("aln.fasta.xz");
      let item = match preset {
        Some(preset) => format!(
          "{{path: '{}', annotation: '{}', partitions: {preset}}}",
          alignment.display(),
          data.join("annotation.gff3").display()
        ),
        None => alignment.display().to_string(),
      };
      vec![
        format!("--tree={}", data.join("tree.nwk").display()),
        format!("--alignment={item}"),
      ]
    }

    fn flu20() -> PathBuf {
      project_root().join("data/flu/h3n2/20")
    }
  }
}
