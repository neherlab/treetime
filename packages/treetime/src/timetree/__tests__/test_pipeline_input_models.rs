#[cfg(test)]
mod tests {
  use crate::branch_lengths::branch_lengths_or_zero;
  use crate::cancel::NoopCancel;
  use crate::error::OperationError;
  use crate::gtr::gtr::GTR;
  use crate::partition::create::Representation;
  use crate::partition::set::build_partition_set;
  use crate::partition::split::SplitInput;
  use crate::progress::NoopProgress;
  use crate::test_utils::marginal_timetree_params;
  use crate::timetree::params::{BranchLengthMode, TimetreeParams};
  use crate::timetree::pipeline::{self, TimetreeSequences};
  use eyre::Report;
  use helpers::{Split, flu20_input, model_values, site_weighted_mean_rate};
  use itertools::Itertools;
  use rstest::rstest;
  use treetime_utils::{make_internal_report, pretty_assert_abs_diff_eq, pretty_assert_eq, pretty_assert_ulps_eq};

  #[rustfmt::skip]
  #[rstest]
  #[case::whole(          Split::Whole,          vec![1])]
  #[case::codon_positions(Split::CodonPositions, vec![1, 2, 3])]
  #[trace]
  fn test_input_mode_returns_the_models_of_the_fitch_fit_on_the_input_tree(
    #[case] split: Split,
    #[case] expected_numbers: Vec<usize>,
  ) -> Result<(), Report> {
    let params = TimetreeParams {
      branch_length_mode: BranchLengthMode::Input,
      ..marginal_timetree_params()
    };
    let input = flu20_input(split)?;
    let TimetreeSequences::Alignments(sequences) = input.sequences.clone() else {
      return Err(make_internal_report!("The input has an alignment"));
    };
    let SplitInput {
      partitions,
      share_groups,
      ..
    } = sequences.split()?;
    let fitch_fit = build_partition_set(
      Representation::resolve(params.dense),
      &input.graph,
      partitions,
      &share_groups,
      &branch_lengths_or_zero(&input.branch_lengths),
      &NoopCancel,
      &NoopProgress,
    )?;
    let expected = model_values(fitch_fit.iter().map(|partition| partition.model().gtr()));

    let output = pipeline::run(&params, input, None, None, &NoopCancel, &NoopProgress, &NoopProgress)
      .map_err(OperationError::into_report)?;

    let numbers = output.partitions.iter().map(|partition| partition.number).collect_vec();
    pretty_assert_eq!(expected_numbers, numbers);
    let gtrs = output
      .partitions
      .iter()
      .map(|partition| partition.model.as_ref().map(|model| model.gtr().clone()))
      .collect::<Option<Vec<GTR>>>()
      .ok_or_else(|| make_internal_report!("Each partition of an input-mode run carries its model"))?;
    pretty_assert_ulps_eq!(expected, model_values(gtrs.iter()), max_ulps = 4);
    pretty_assert_abs_diff_eq!(1.0, site_weighted_mean_rate(&output.partitions, &gtrs), epsilon = 1e-12);
    Ok(())
  }

  mod helpers {
    use crate::alphabet::alphabet::Alphabet;
    use crate::gtr::get_gtr::GtrModel;
    use crate::gtr::gtr::GTR;
    use crate::partition::result::PartitionResult;
    use crate::partition::split::SequenceInput;
    use crate::test_utils::{
      Columns, TestDataset, codon_positions_input, dates_by_node, leaf_seq_inputs, sequence_source,
    };
    use crate::timetree::pipeline::{TimetreeInput, TimetreeSequences};
    use eyre::Report;
    use itertools::izip;
    use ndarray::Array1;
    use treetime_io::nwk::nwk_read;
    use treetime_utils::cast::ToF64Exact;

    #[derive(Clone, Copy, Debug)]
    pub(super) enum Split {
      Whole,
      CodonPositions,
    }

    pub(super) fn flu20_input(split: Split) -> Result<TimetreeInput, Report> {
      let dataset = TestDataset::Flu20;
      let parsed = nwk_read(dataset.tree().as_bytes())?;
      let names = parsed.names.clone();
      let records = dataset.alignment_columns(Columns::WholeCodons)?;
      let source = sequence_source(Alphabet::default(), leaf_seq_inputs(&parsed.graph, &names, records))?;
      let sequences = match split {
        Split::Whole => SequenceInput::whole_alignments(vec![source], &GtrModel::Infer)?,
        Split::CodonPositions => codon_positions_input(vec![source], &GtrModel::Infer)?,
      };
      let dates = dates_by_node(dataset.dates()?, &parsed.graph, &names);
      Ok(TimetreeInput {
        graph: parsed.graph,
        names,
        sequences: TimetreeSequences::Alignments(sequences),
        dates: Some(dates),
        branch_lengths: parsed.branch_lengths,
      })
    }

    pub(super) fn model_values<'a>(gtrs: impl Iterator<Item = &'a GTR>) -> Array1<f64> {
      gtrs
        .flat_map(|gtr| gtr.W().iter().chain(gtr.pi().iter()).copied().collect::<Vec<_>>())
        .collect()
    }

    pub(super) fn site_weighted_mean_rate(partitions: &[PartitionResult], gtrs: &[GTR]) -> f64 {
      let sites = partitions.iter().map(|partition| partition.sites).sum::<usize>();
      let weighted = izip!(partitions, gtrs)
        .map(|(partition, gtr)| partition.sites.to_f64_exact() * gtr.mu())
        .sum::<f64>();
      weighted / sites.to_f64_exact()
    }
  }
}
