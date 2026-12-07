#[cfg(test)]
mod tests {
  use crate::ancestral::plan::ReconstructionMethod;
  use crate::constants::MIN_BRANCH_LENGTH_FRACTION;
  use crate::gtr::get_gtr::{GtrModel, GtrModelName, HKY85Params, JC69Params};
  use crate::partition::create::Representation;
  use crate::test_utils::RecordingLog;
  use eyre::Report;
  use helpers::{
    Fixture, JC69TwoTaxaSite, TWO_TAXA_LENGTH, codon_entry, entry, jc69_two_taxa_site_likelihoods, log_lh_by_partition,
    rate_alone, rate_of_second_alignment, rates, reconstruct, run_pipeline, sites_entry,
  };
  use itertools::Itertools;
  use ndarray::array;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use treetime_utils::cast::ToF64Exact;
  use treetime_utils::pretty_assert_abs_diff_eq;

  #[rustfmt::skip]
  #[rstest]
  #[case::dense( Representation::Dense )]
  #[case::sparse(Representation::Sparse)]
  #[trace]
  fn test_ancestral_partitions_of_a_split_alignment_floor_zero_length_branches_at_the_alignment_length(
    #[case] representation: Representation,
  ) -> Result<(), Report> {
    let fixture = Fixture::two_taxa()?;
    let jc69 = GtrModel::JC69(JC69Params {
      mu: Some(1.0),
      ..JC69Params::default()
    });
    let entries = vec![sites_entry("1-2", jc69.clone()), sites_entry("3-4", jc69)];

    let actual = log_lh_by_partition(&fixture, &entries, ReconstructionMethod::Marginal(representation))?;

    let floor = MIN_BRANCH_LENGTH_FRACTION / TWO_TAXA_LENGTH.to_f64_exact();
    let JC69TwoTaxaSite { same, different } = jc69_two_taxa_site_likelihoods(2.0 * floor);
    let expected = array![2.0 * same.ln(), same.ln() + different.ln()];
    pretty_assert_abs_diff_eq!(expected, actual, epsilon = 1e-12);
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::dense( Representation::Dense )]
  #[case::sparse(Representation::Sparse)]
  #[trace]
  fn test_ancestral_inferred_rates_of_a_split_alignment_equal_the_rates_of_their_columns_alone(
    #[case] representation: Representation,
  ) -> Result<(), Report> {
    let fixture = Fixture::new()?;
    let method = ReconstructionMethod::Marginal(representation);
    let mut entries = (1..=3).map(|position| codon_entry(position, GtrModel::Infer)).collect_vec();
    entries.push(entry(2, None, GtrModel::Infer));
    let expected = (1..=3)
      .map(|position| rate_alone(&fixture, codon_entry(position, GtrModel::Infer), method))
      .chain([rate_of_second_alignment(&fixture, method)])
      .collect::<Result<Vec<_>, Report>>()?;

    let actual = rates(&reconstruct(&fixture, &entries, method)?);

    assert_eq!(expected, actual);
    Ok(())
  }

  #[test]
  fn test_ancestral_named_partitions_of_a_split_alignment_keep_the_rate_of_their_model() -> Result<(), Report> {
    let fixture = Fixture::new()?;
    let method = ReconstructionMethod::Marginal(Representation::Dense);
    let entries = vec![
      codon_entry(1, GtrModel::Infer),
      codon_entry(2, GtrModel::Infer),
      codon_entry(
        3,
        GtrModel::JC69(JC69Params {
          mu: Some(2.0),
          ..JC69Params::default()
        }),
      ),
      entry(2, None, GtrModel::Infer),
    ];
    let expected = vec![
      rate_alone(&fixture, codon_entry(1, GtrModel::Infer), method)?,
      rate_alone(&fixture, codon_entry(2, GtrModel::Infer), method)?,
      2.0,
      rate_of_second_alignment(&fixture, method)?,
    ];

    let actual = rates(&reconstruct(&fixture, &entries, method)?);

    assert_eq!(expected, actual);
    Ok(())
  }

  #[test]
  fn test_ancestral_partition_results_carry_the_model_of_their_entry() -> Result<(), Report> {
    let fixture = Fixture::new()?;
    let hky85 = GtrModel::HKY85(HKY85Params {
      mu: Some(1.0),
      kappa: 4.0,
      ..HKY85Params::default()
    });
    let entries = vec![entry(1, None, GtrModel::Infer), entry(2, None, hky85.clone())];

    let output = run_pipeline(&fixture, &entries, &RecordingLog::default())?;

    let summary = output
      .partitions
      .iter()
      .map(|partition| (partition.number, partition.alignment, partition.model_name))
      .collect_vec();
    assert_eq!(vec![(1, 1, GtrModelName::Infer), (2, 2, GtrModelName::HKY85)], summary);
    let expected = hky85.build(fixture.alphabet.name())?;
    let actual = output.partitions[1]
      .model
      .as_ref()
      .expect("a marginal run fits a model")
      .gtr();
    assert_eq!(
      (expected.W().clone(), expected.pi().clone(), expected.mu()),
      (actual.W().clone(), actual.pi().clone(), actual.mu())
    );
    Ok(())
  }

  mod helpers {
    use crate::alphabet::alphabet::Alphabet;
    use crate::ancestral::params::{AncestralParams, MethodAncestral};
    use crate::ancestral::pipeline::{AncestralOutput, run};
    use crate::ancestral::plan::{
      ReconstructedPartition, ReconstructionMethod, ReconstructionOptions, reconstruct_partitions,
    };
    use crate::branch_lengths::branch_lengths_or_zero;
    use crate::cancel::NoopCancel;
    use crate::error::OperationError;
    use crate::gtr::gamma::NO_RATE_VARIATION;
    use crate::gtr::get_gtr::GtrModel;
    use crate::partition::marginal::sample::SampleMode;
    use crate::partition::resolve::{PartitionEntry, resolve_partitions};
    use crate::partition::sites::SiteRange;
    use crate::partition::split::SequenceInput;
    use crate::progress::{LogSink, NoopProgress};
    use crate::seq::alignment::{AncestralInput, EdgeSeqInput};
    use crate::test_utils::{TestDataset, complete_sequence_source, get_common_length};
    use eyre::Report;
    use itertools::Itertools;
    use ndarray::Array1;
    use std::str::FromStr;
    use treetime_graph::graph::Graph;
    use treetime_io::nwk::nwk_read;
    use treetime_primitives::{AlignmentRecord, Seq};
    use treetime_utils::sync::random::get_random_number_generator;

    pub(super) const CODON_BLOCK: usize = 900;

    pub(super) const TWO_TAXA_LENGTH: usize = 4;

    pub(super) struct Fixture {
      pub(super) alphabet: Alphabet,
      tree: &'static str,
      alignments: Vec<(&'static str, Vec<AlignmentRecord>)>,
    }

    impl Fixture {
      pub(super) fn new() -> Result<Self, Report> {
        let records = TestDataset::Flu20.alignment()?;
        let length = get_common_length(&records)?;
        let block = |first: usize, last: usize| {
          records
            .iter()
            .map(|record| AlignmentRecord {
              name: record.name.clone(),
              seq: Seq::from(&record.seq.as_slice()[first..last]),
            })
            .collect_vec()
        };
        Ok(Self {
          alphabet: Alphabet::default(),
          tree: TestDataset::Flu20.tree(),
          alignments: vec![
            ("first.fasta", block(0, CODON_BLOCK)),
            ("second.fasta", block(CODON_BLOCK, length)),
          ],
        })
      }

      pub(super) fn two_taxa() -> Result<Self, Report> {
        let record = |name: &str, seq: &str| -> Result<AlignmentRecord, Report> {
          Ok(AlignmentRecord {
            name: name.to_owned(),
            seq: Seq::try_from_str(seq)?,
          })
        };
        Ok(Self {
          alphabet: Alphabet::default(),
          tree: "(A:0,B:0)root;",
          alignments: vec![("two_taxa.fasta", vec![record("A", "ACGT")?, record("B", "ACGA")?])],
        })
      }

      fn input(&self, entries: &[PartitionEntry]) -> Result<AncestralInput, Report> {
        let parse = nwk_read(self.tree.as_bytes())?;
        let alignments = self
          .alignments
          .iter()
          .map(|(path, records)| {
            complete_sequence_source(&parse.graph, &parse.names, records.clone(), &self.alphabet, path)
          })
          .collect::<Result<Vec<_>, Report>>()?;
        let lengths = alignments.iter().map(|alignment| alignment.length).collect_vec();
        let partitions = resolve_partitions(
          entries,
          &lengths,
          &GtrModel::Infer,
          Some(self.alphabet.name()),
          NO_RATE_VARIATION,
        )?
        .plans;
        Ok(AncestralInput {
          edges: parse
            .branch_lengths
            .into_iter()
            .map(|(key, branch_length)| (key, EdgeSeqInput { branch_length }))
            .collect(),
          graph: parse.graph,
          sequences: SequenceInput {
            alignments,
            partitions,
            share_groups: vec![],
          },
          scopes: None,
        })
      }
    }

    pub(super) fn codon_entry(position: usize, model: GtrModel) -> PartitionEntry {
      let range = SiteRange::from_str(&format!("{position}-{CODON_BLOCK}\\3")).expect("the codon range is valid");
      entry(1, Some(vec![range]), model)
    }

    pub(super) fn sites_entry(sites: &str, model: GtrModel) -> PartitionEntry {
      let range = SiteRange::from_str(sites).expect("the site range is valid");
      entry(1, Some(vec![range]), model)
    }

    pub(super) fn entry(alignment: usize, sites: Option<Vec<SiteRange>>, model: GtrModel) -> PartitionEntry {
      PartitionEntry {
        name: None,
        alignment: Some(alignment),
        sites,
        model,
        codon_positions: None,
      }
    }

    pub(super) fn reconstruct(
      fixture: &Fixture,
      entries: &[PartitionEntry],
      method: ReconstructionMethod,
    ) -> Result<Vec<ReconstructedPartition>, Report> {
      Ok(reconstruct_with_graph(fixture, entries, method)?.1)
    }

    pub(super) fn log_lh_by_partition(
      fixture: &Fixture,
      entries: &[PartitionEntry],
      method: ReconstructionMethod,
    ) -> Result<Array1<f64>, Report> {
      let (graph, partitions) = reconstruct_with_graph(fixture, entries, method)?;
      partitions
        .iter()
        .map(|partition| {
          let log_lh = partition
            .partition
            .log_lh(&graph)?
            .expect("a marginal partition has a likelihood");
          Ok(log_lh.value())
        })
        .collect()
    }

    pub(super) struct JC69TwoTaxaSite {
      pub(super) same: f64,
      pub(super) different: f64,
    }

    pub(super) fn jc69_two_taxa_site_likelihoods(path_length: f64) -> JC69TwoTaxaSite {
      let decay = (-4.0 / 3.0 * path_length).exp();
      let change = -(-4.0 / 3.0 * path_length).exp_m1();
      JC69TwoTaxaSite {
        same: 0.25 * (0.25 + 0.75 * decay),
        different: 0.25 * 0.25 * change,
      }
    }

    fn reconstruct_with_graph(
      fixture: &Fixture,
      entries: &[PartitionEntry],
      method: ReconstructionMethod,
    ) -> Result<(Graph, Vec<ReconstructedPartition>), Report> {
      let input = fixture.input(entries)?;
      let branch_lengths = branch_lengths_or_zero(&input.branch_lengths());
      let AncestralInput { graph, sequences, .. } = input;
      let partitions = reconstruct_partitions(
        &graph,
        None,
        method,
        sequences.split()?,
        &branch_lengths,
        &ReconstructionOptions::new(false, SampleMode::Argmax),
        &mut get_random_number_generator(0),
        &NoopCancel,
        &NoopProgress,
        &NoopProgress,
      )?;
      Ok((graph, partitions))
    }

    pub(super) fn run_pipeline(
      fixture: &Fixture,
      entries: &[PartitionEntry],
      log: &dyn LogSink,
    ) -> Result<AncestralOutput, OperationError> {
      let input = fixture.input(entries).map_err(OperationError::InvalidInput)?;
      let params = AncestralParams {
        method: MethodAncestral::Marginal,
        dense: Some(true),
        include_leaves: true,
        report_ambiguous: true,
        impute_missing_data: false,
        seed: 0,
        sample_from_profile: SampleMode::Argmax,
      };
      run(&params, input, None, &NoopCancel, &NoopProgress, log)
    }

    pub(super) fn rates(partitions: &[ReconstructedPartition]) -> Vec<f64> {
      partitions
        .iter()
        .map(|partition| {
          partition
            .partition
            .model()
            .map(|model| model.gtr().mu())
            .expect("a marginal partition has a model")
        })
        .collect()
    }

    pub(super) fn rate_alone(
      fixture: &Fixture,
      columns: PartitionEntry,
      method: ReconstructionMethod,
    ) -> Result<f64, Report> {
      let entries = [
        columns,
        entry(1, None, GtrModel::Infer),
        entry(2, None, GtrModel::Infer),
      ];
      Ok(rates(&reconstruct(fixture, &entries, method)?)[0])
    }

    pub(super) fn rate_of_second_alignment(fixture: &Fixture, method: ReconstructionMethod) -> Result<f64, Report> {
      let entries = [entry(1, None, GtrModel::Infer), entry(2, None, GtrModel::Infer)];
      Ok(rates(&reconstruct(fixture, &entries, method)?)[1])
    }
  }
}
