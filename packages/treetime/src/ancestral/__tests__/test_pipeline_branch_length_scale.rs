#[cfg(test)]
mod tests {
  use crate::gtr::get_gtr::{GtrModel, JC69Params};
  use crate::test_utils::{RecordingLog, TestDataset};
  use eyre::Report;
  use helpers::reconstruct_with_scaled_branch_lengths;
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

    reconstruct_with_scaled_branch_lengths(TestDataset::Flu20, &model, scale, &log)?;

    let actual = log
      .warnings()
      .iter()
      .filter(|message| message.contains("The given `mu` does not match the unit of the branch lengths"))
      .count();
    assert_eq!(expected, actual);
    Ok(())
  }

  mod helpers {
    use crate::alphabet::alphabet::Alphabet;
    use crate::ancestral::params::{AncestralParams, MethodAncestral};
    use crate::ancestral::pipeline::run;
    use crate::cancel::NoopCancel;
    use crate::gtr::get_gtr::GtrModel;
    use crate::partition::marginal::sample::SampleMode;
    use crate::partition::resolve::resolve_partitions;
    use crate::partition::split::{ModelSettings, SequenceInput};
    use crate::progress::{LogSink, NoopProgress};
    use crate::seq::alignment::{AncestralInput, EdgeSeqInput};
    use crate::test_utils::{RecordingLog, TestDataset, complete_sequence_source};
    use eyre::Report;
    use treetime_io::nwk::nwk_read;

    pub(super) fn reconstruct_with_scaled_branch_lengths(
      dataset: TestDataset,
      model: &GtrModel,
      scale: f64,
      log: &RecordingLog,
    ) -> Result<(), Report> {
      let alphabet = Alphabet::default();
      let parse = nwk_read(dataset.tree().as_bytes())?;
      let source = complete_sequence_source(&parse.graph, &parse.names, dataset.alignment()?, &alphabet, "aln.fasta")?;
      let partitions = resolve_partitions(&[], &[source.length], model, Some(alphabet.name()))?.plans;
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
          models: ModelSettings::default(),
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
