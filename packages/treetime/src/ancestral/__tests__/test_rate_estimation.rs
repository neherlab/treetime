#[cfg(test)]
mod tests {
  use crate::gtr::get_gtr::{GtrModel, HKY85Params, JC69Params};
  use crate::partition::create::Representation;
  use crate::partition::rate_rule::RateRule;
  use crate::test_utils::RecordingLog;
  use eyre::Report;
  use helpers::{Reconstruction, diverged_pair, reconstruct, star_tree};
  use ndarray::array;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use treetime_utils::cast::ToF64Exact;
  use treetime_utils::pretty_assert_abs_diff_eq;

  #[rustfmt::skip]
  #[rstest]
  #[case::sparse_in_substitutions(Representation::Sparse, 1.0 )]
  #[case::dense_in_substitutions( Representation::Dense,  1.0 )]
  #[case::sparse_far_below_start( Representation::Sparse, 1e6 )]
  #[case::dense_far_below_start(  Representation::Dense,  1e6 )]
  #[case::sparse_far_above_start( Representation::Sparse, 1e-5)]
  #[case::dense_far_above_start(  Representation::Dense,  1e-5)]
  #[trace]
  fn test_rate_estimation_finds_the_jc69_distance_of_two_sequences(
    #[case] representation: Representation,
    #[case] scale: f64,
  ) -> Result<(), Report> {
    let (sites, mismatches, path_length) = (1000, 100, 0.4 * scale);
    let fraction = mismatches.to_f64_exact() / sites.to_f64_exact();
    let expected = -0.75 * (1.0 - 4.0 * fraction / 3.0).ln() / path_length;

    let Reconstruction { mu, .. } = reconstruct(
      &star_tree(path_length / 2.0),
      &diverged_pair(sites, mismatches),
      representation,
      &GtrModel::JC69(JC69Params::default()),
      RateRule::Estimated,
      &RecordingLog::default(),
    )?;

    pretty_assert_abs_diff_eq!(expected.ln(), mu.ln(), epsilon = 1e-4);
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::sparse(Representation::Sparse)]
  #[case::dense( Representation::Dense )]
  #[trace]
  fn test_rate_estimation_takes_the_lower_end_on_an_alignment_without_change(
    #[case] representation: Representation,
  ) -> Result<(), Report> {
    let log = RecordingLog::default();
    let lowest_rate = 1e-20_f64;
    let expected_warnings = vec![format!(
      "Partition 1: the likelihood still rises as the substitution rate falls to mu = {lowest_rate:.3e}, the lower \
       end of the search, so the data do not bound the rate. An alignment without changes on the tree gives this. The \
       reconstruction uses this rate"
    )];

    let reconstruction = reconstruct(
      &star_tree(0.1),
      &diverged_pair(40, 0),
      representation,
      &GtrModel::JC69(JC69Params::default()),
      RateRule::Estimated,
      &log,
    )?;

    pretty_assert_abs_diff_eq!(lowest_rate.ln(), reconstruction.mu.ln(), epsilon = 1e-12);
    assert_eq!(expected_warnings, log.warnings());
    assert_eq!(vec![reconstruction.sequences["A"].clone()], reconstruction.distinct_sequences());
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::sparse(Representation::Sparse)]
  #[case::dense( Representation::Dense )]
  #[trace]
  fn test_rate_estimation_takes_the_upper_end_on_a_saturated_alignment(
    #[case] representation: Representation,
  ) -> Result<(), Report> {
    let log = RecordingLog::default();
    let highest_rate = 1e20_f64;
    let expected_warnings = vec![format!(
      "Partition 1: the likelihood still rises as the substitution rate grows to mu = {highest_rate:.3e}, the upper \
       end of the search, so the data do not bound the rate. A saturated alignment, whose sequences differ at most \
       sites, gives this. The reconstruction uses this rate"
    )];

    let Reconstruction { mu, .. } = reconstruct(
      "(A:0.1,B:0.1)root;",
      &diverged_pair(40, 32),
      representation,
      &GtrModel::JC69(JC69Params::default()),
      RateRule::Estimated,
      &log,
    )?;

    pretty_assert_abs_diff_eq!(highest_rate.ln(), mu.ln(), epsilon = 1e-12);
    assert_eq!(expected_warnings, log.warnings());
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::sparse(Representation::Sparse)]
  #[case::dense( Representation::Dense )]
  #[trace]
  fn test_rate_estimation_succeeds_on_a_tree_without_branch_lengths(
    #[case] representation: Representation,
  ) -> Result<(), Report> {
    let Reconstruction { mu, .. } = reconstruct(
      "((A,B),C)root;",
      &helpers::three_sequences(),
      representation,
      &GtrModel::JC69(JC69Params::default()),
      RateRule::Estimated,
      &RecordingLog::default(),
    )?;

    assert!(mu.is_finite() && mu > 0.0, "expected a finite positive rate, got {mu}");
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::sparse(Representation::Sparse)]
  #[case::dense( Representation::Dense )]
  #[trace]
  fn test_rate_estimation_keeps_a_given_rate_of_zero(#[case] representation: Representation) -> Result<(), Report> {
    let model = GtrModel::JC69(JC69Params {
      mu: Some(0.0),
      ..JC69Params::default()
    });
    let run = |rate: RateRule| {
      reconstruct(
        "((A:0.1,B:0.2):0.1,C:0.3)root;",
        &helpers::three_sequences(),
        representation,
        &model,
        rate,
        &RecordingLog::default(),
      )
    };
    let expected = run(RateRule::Unit)?;

    let actual = run(RateRule::Estimated)?;

    assert_eq!(expected, actual);
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::sparse(Representation::Sparse)]
  #[case::dense( Representation::Dense )]
  #[trace]
  fn test_rate_estimation_gives_the_same_reconstruction_at_every_branch_length_scale(
    #[case] representation: Representation,
  ) -> Result<(), Report> {
    let model = GtrModel::HKY85(HKY85Params {
      kappa: 3.0,
      pi: Some(array![0.3, 0.2, 0.2, 0.3]),
      ..HKY85Params::default()
    });
    let fasta = helpers::five_sequences();
    let run = |scale: f64| {
      reconstruct(
        &helpers::five_tip_tree(scale),
        &fasta,
        representation,
        &model,
        RateRule::Estimated,
        &RecordingLog::default(),
      )
    };

    let divergence = run(1.0)?;
    let scaled = run(1000.0)?;

    assert_eq!(
      (&divergence.sequences, &divergence.mutations),
      (&scaled.sequences, &scaled.mutations)
    );
    pretty_assert_abs_diff_eq!(divergence.mu.ln(), (1000.0 * scaled.mu).ln(), epsilon = 1e-4);
    Ok(())
  }

  mod helpers {
    use crate::alphabet::alphabet::Alphabet;
    use crate::ancestral::plan::{ReconstructionMethod, ReconstructionOptions, reconstruct_partition};
    use crate::branch_lengths::branch_lengths_or_zero;
    use crate::cancel::NoopCancel;
    use crate::gtr::get_gtr::GtrModel;
    use crate::partition::alignment_sequences::{PartitionSequences, StreamOptions};
    use crate::partition::create::Representation;
    use crate::partition::marginal::sample::SampleMode;
    use crate::partition::rate_rule::RateRule;
    use crate::progress::NoopProgress;
    use crate::seq::sink::{SeqStream, SeqTrack};
    use crate::test_utils::{RecordingLog, RecordingSeqSink, leaf_seq_inputs};
    use eyre::Report;
    use itertools::Itertools;
    use std::collections::BTreeMap;
    use treetime_io::fasta::fasta_read;
    use treetime_io::nwk::nwk_read;
    use treetime_primitives::AlignmentRecord;
    use treetime_utils::make_internal_report;
    use treetime_utils::sync::random::get_random_number_generator;

    #[derive(Clone, Debug, PartialEq)]
    pub(super) struct Reconstruction {
      pub(super) mu: f64,
      pub(super) sequences: BTreeMap<String, String>,
      pub(super) mutations: BTreeMap<String, String>,
    }

    impl Reconstruction {
      pub(super) fn distinct_sequences(&self) -> Vec<String> {
        self.sequences.values().unique().cloned().collect()
      }
    }

    pub(super) fn reconstruct(
      newick: &str,
      fasta: &str,
      representation: Representation,
      model: &GtrModel,
      rate: RateRule,
      log: &RecordingLog,
    ) -> Result<Reconstruction, Report> {
      let alphabet = Alphabet::default();
      let records = fasta_read(fasta.as_bytes(), &alphabet)?
        .into_iter()
        .map(AlignmentRecord::from)
        .collect_vec();
      let parse = nwk_read(newick.as_bytes())?;
      let names = parse.names.clone();
      let graph = &parse.graph;
      let partition = reconstruct_partition(
        graph,
        ReconstructionMethod::Marginal(representation),
        "Partition 1",
        model,
        rate,
        alphabet,
        leaf_seq_inputs(graph, &names, records),
        &branch_lengths_or_zero(&parse.branch_lengths),
        &ReconstructionOptions::new(false, SampleMode::Argmax),
        &mut get_random_number_generator(0),
        &NoopCancel,
        &NoopProgress,
        log,
      )?;
      let mu = partition
        .gtr()
        .ok_or_else(|| make_internal_report!("A marginal reconstruction has no model"))?
        .mu();
      let mut sink = RecordingSeqSink::default();
      let derived = partition.stream_sequences(
        graph,
        SeqTrack::Nuc(1),
        StreamOptions {
          include_leaves: true,
          report_unknown: false,
        },
        Some(SeqStream::new(&mut sink, &names)),
      )?;
      let sequences = sink
        .items
        .into_iter()
        .map(|(key, _, seq)| (names[key].to_owned(), seq.as_str().to_owned()))
        .collect();
      let mutations = graph
        .get_edges()
        .map(|edge| {
          (
            names[edge.target()].to_owned(),
            format!("{:?}", derived.edge_mutations[&edge.key()]),
          )
        })
        .collect();
      Ok(Reconstruction {
        mu,
        sequences,
        mutations,
      })
    }

    pub(super) fn diverged_pair(sites: usize, mismatches: usize) -> String {
      let a = "ACGT".chars().cycle().take(sites).collect::<String>();
      let b = "CGTA"
        .chars()
        .cycle()
        .take(mismatches)
        .chain(a.chars().skip(mismatches))
        .collect::<String>();
      format!(">A\n{a}\n>B\n{b}\n")
    }

    pub(super) fn star_tree(branch_length: f64) -> String {
      format!("(A:{branch_length},B:{branch_length})root;")
    }

    pub(super) fn three_sequences() -> String {
      [
        ">A",
        "ACGTACGTACGTACGTACGT",
        ">B",
        "ACGTACCTACGTACGAACGT",
        ">C",
        "TCGTACGTACTTACGTACGA",
        "",
      ]
      .join("\n")
    }

    pub(super) fn five_sequences() -> String {
      [
        ">A",
        "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT",
        ">B",
        "ACGTACGTACCTACGTACGTACGAACGTACGTACGTACGT",
        ">C",
        "ACGTATGTACCTACGTACGTACGAACGTACGTGCGTACGT",
        ">D",
        "GCGTACGTACGTACTTACGTACGTACGTACCTACGTACGA",
        ">E",
        "GCGTACGTACGTACTTACGTTCGTACGTACCTACGTACGA",
        "",
      ]
      .join("\n")
    }

    pub(super) fn five_tip_tree(scale: f64) -> String {
      let length = |base: f64| base * scale;
      format!(
        "(((A:{},B:{}):{},C:{}):{},(D:{},E:{}):{})root;",
        length(0.02),
        length(0.03),
        length(0.02),
        length(0.06),
        length(0.04),
        length(0.05),
        length(0.02),
        length(0.03)
      )
    }
  }
}
