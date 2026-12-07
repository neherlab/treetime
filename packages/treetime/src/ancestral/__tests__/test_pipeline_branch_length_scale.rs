#[cfg(test)]
mod tests {
  use crate::gtr::get_gtr::{GtrModel, JC69Params};
  use crate::test_utils::{RecordingLog, TestDataset};
  use eyre::Report;
  use helpers::{reconstruct_with_scaled_branch_lengths, records};
  use indoc::indoc;
  use pretty_assertions::assert_eq;
  use rstest::rstest;

  #[rustfmt::skip]
  #[rstest]
  #[case::given_rate_on_the_divergence_tree(true,  1.0,   0)]
  #[case::given_rate_on_a_tree_in_years(    true,  250.0, 1)]
  #[case::estimated_rate_on_a_tree_in_years(false, 250.0, 0)]
  #[trace]
  fn test_ancestral_warns_when_the_branch_lengths_imply_far_more_substitutions_under_a_given_rate(
    #[case] given_rate: bool,
    #[case] scale: f64,
    #[case] expected: usize,
  ) -> Result<(), Report> {
    let log = RecordingLog::default();
    let model = if given_rate {
      GtrModel::JC69(JC69Params {
        mu: Some(1.0),
        ..JC69Params::default()
      })
    } else {
      GtrModel::Infer
    };

    let dataset = TestDataset::Flu20;
    reconstruct_with_scaled_branch_lengths(dataset.tree(), dataset.alignment()?, &model, scale, &log)?;

    let actual = log
      .warnings()
      .iter()
      .filter(|message| message.contains("The given `mu` does not match the unit of the branch lengths"))
      .count();
    assert_eq!(expected, actual);
    Ok(())
  }

  #[test]
  fn test_ancestral_warns_only_about_the_unbounded_rate_of_a_saturated_alignment() -> Result<(), Report> {
    let log = RecordingLog::default();
    let alignment = records(indoc! {"
      >A
      ACGTACGTACGTACGTACGT
      >B
      CGTACGTACGTACGTACGTA
    "})?;
    let expected_warnings = vec![format!(
      "Partition 1: the likelihood still rises as the substitution rate grows to mu = {:.3e}, the upper end of the \
       search, so the data do not bound the rate. A saturated alignment, whose sequences differ at most sites, gives \
       this. The reconstruction uses this rate",
      1e20_f64
    )];

    reconstruct_with_scaled_branch_lengths(
      "(A:0.1,B:0.1)root;",
      alignment,
      &GtrModel::JC69(JC69Params::default()),
      1.0,
      &log,
    )?;

    assert_eq!(expected_warnings, log.warnings());
    Ok(())
  }

  mod helpers {
    use crate::alphabet::alphabet::Alphabet;
    use crate::ancestral::params::{AncestralParams, MethodAncestral};
    use crate::ancestral::pipeline::run;
    use crate::cancel::NoopCancel;
    use crate::gtr::gamma::NO_RATE_VARIATION;
    use crate::gtr::get_gtr::GtrModel;
    use crate::partition::marginal::sample::SampleMode;
    use crate::partition::resolve::resolve_partitions;
    use crate::partition::split::SequenceInput;
    use crate::progress::{LogSink, NoopProgress};
    use crate::seq::alignment::{AncestralInput, EdgeSeqInput};
    use crate::test_utils::{RecordingLog, complete_sequence_source};
    use eyre::Report;
    use itertools::Itertools;
    use treetime_io::fasta::fasta_read;
    use treetime_io::nwk::nwk_read;
    use treetime_primitives::AlignmentRecord;

    pub(super) fn records(fasta: &str) -> Result<Vec<AlignmentRecord>, Report> {
      Ok(
        fasta_read(fasta.as_bytes(), &Alphabet::default())?
          .into_iter()
          .map(AlignmentRecord::from)
          .collect_vec(),
      )
    }

    pub(super) fn reconstruct_with_scaled_branch_lengths(
      tree: &str,
      alignment: Vec<AlignmentRecord>,
      model: &GtrModel,
      scale: f64,
      log: &RecordingLog,
    ) -> Result<(), Report> {
      let alphabet = Alphabet::default();
      let parse = nwk_read(tree.as_bytes())?;
      let source = complete_sequence_source(&parse.graph, &parse.names, alignment, &alphabet, "aln.fasta")?;
      let partitions =
        resolve_partitions(&[], &[source.length], model, Some(alphabet.name()), NO_RATE_VARIATION)?.plans;
      let input = AncestralInput {
        edges: parse
          .branch_lengths
          .into_iter()
          .map(|(key, branch_length)| {
            let branch_length = branch_length.map(|length| length * scale);
            (key, EdgeSeqInput { branch_length })
          })
          .collect(),
        graph: parse.graph,
        sequences: SequenceInput {
          alignments: vec![source],
          partitions,
          share_groups: vec![],
        },
        scopes: None,
      };
      let params = AncestralParams {
        method: MethodAncestral::Marginal,
        dense: None,
        include_leaves: true,
        report_ambiguous: false,
        impute_missing_data: false,
        seed: 0,
        sample_from_profile: SampleMode::Argmax,
      };
      let log: &dyn LogSink = log;
      run(&params, input, None, &NoopCancel, &NoopProgress, log).map_err(|err| err.into_report())?;
      Ok(())
    }
  }
}
