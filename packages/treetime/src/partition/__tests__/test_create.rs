#[cfg(test)]
mod tests {
  use crate::alphabet::alphabet::{Alphabet, AlphabetName};
  use crate::cancel::NoopCancel;
  use crate::gtr::gamma::NO_RATE_VARIATION;
  use crate::gtr::get_gtr::{GtrModel, GtrModelName, JC69Params, K80Params, k80};
  use crate::gtr::shared_params::SharedParams;
  use crate::partition::create::{PartitionInput, Representation, build_marginal_partition, build_marginal_partitions};
  use crate::partition::marginal::reconstruction::MarginalReconstruction;
  use crate::partition::rate_rule::RateRule;
  use crate::partition::share::{ShareGroup, ShareReason};
  use crate::pretty_assert_ulps_eq;
  use crate::progress::NoopProgress;
  use crate::test_utils::marginal_update_reconstruction;
  use eyre::Report;
  use ndarray::Array1;
  use pretty_assertions::assert_eq;
  use pretty_assertions::assert_ne;
  use rstest::rstest;
  use std::num::NonZeroUsize;
  use treetime_graph::scope::Inheritance;
  use treetime_utils::assert_error;

  #[rustfmt::skip]
  #[rstest]
  #[case::sparse_infer_unit(  Representation::Sparse, GtrModelName::Infer, RateRule::Unit,   false, helpers::fitch_inferred_gtr_unit_rate)]
  #[case::sparse_infer_fitted(Representation::Sparse, GtrModelName::Infer, RateRule::Fitted, false, helpers::fitch_inferred_gtr)]
  #[case::sparse_jc69(        Representation::Sparse, GtrModelName::JC69,  RateRule::Unit,   false, helpers::jc69_gtr)]
  #[case::dense_infer_unit(   Representation::Dense,  GtrModelName::Infer, RateRule::Unit,   true,  helpers::fitch_inferred_gtr_unit_rate)]
  #[case::dense_infer_fitted( Representation::Dense,  GtrModelName::Infer, RateRule::Fitted, true,  helpers::fitch_inferred_gtr)]
  #[case::dense_jc69(         Representation::Dense,  GtrModelName::JC69,  RateRule::Unit,   true,  helpers::jc69_gtr)]
  #[trace]
  fn test_build_marginal_partition_selects_representation_and_gtr(
    #[case] representation: Representation,
    #[case] model: GtrModelName,
    #[case] rate: RateRule,
    #[case] expected_dense: bool,
    #[case]
    #[notrace]
    expected_gtr: helpers::GtrOracle,
  ) -> Result<(), Report> {
    let input = helpers::Input::star(&[("A", "ACGT"), ("B", "ACGT"), ("C", "ACGA")])?;

    let reconstruction = build_marginal_partition(
      representation,
      &GtrModel::from(model),
      rate,
      NO_RATE_VARIATION,
      &input.graph,
      Alphabet::default(),
      input.node_inputs.clone(),
      &input.branch_lengths,
      &NoopCancel,
      &NoopProgress,
    )?;

    assert_eq!(expected_dense, matches!(reconstruction, MarginalReconstruction::Dense(_)));
    assert_eq!(4, reconstruction.view().length());
    assert_eq!(
      format!("{:#?}", expected_gtr(&input)?),
      format!("{:#?}", reconstruction.model().gtr())
    );
    let (updated, _) = marginal_update_reconstruction(reconstruction, &input.graph, &input.branch_lengths)?;
    assert_eq!("ACGT", updated.view().root_sequence(&input.graph)?.to_string());
    Ok(())
  }

  #[rstest]
  #[case::dense(Representation::Dense)]
  #[case::sparse(Representation::Sparse)]
  #[trace]
  fn test_build_marginal_partition_named_model_keeps_its_parameters(
    #[case] representation: Representation,
  ) -> Result<(), Report> {
    let input = helpers::Input::star(&[("A", "ACGT"), ("B", "ACGT"), ("C", "ACGA")])?;
    let params = K80Params {
      mu: Some(0.5),
      kappa: 4.0,
      ..K80Params::default()
    };

    let reconstruction = build_marginal_partition(
      representation,
      &GtrModel::K80(params),
      RateRule::Fitted,
      NO_RATE_VARIATION,
      &input.graph,
      Alphabet::default(),
      input.node_inputs.clone(),
      &input.branch_lengths,
      &NoopCancel,
      &NoopProgress,
    )?;

    assert_eq!(
      format!("{:#?}", k80(params)?),
      format!("{:#?}", reconstruction.model().gtr())
    );
    Ok(())
  }

  #[rstest]
  #[case::dense(Representation::Dense)]
  #[case::sparse(Representation::Sparse)]
  #[trace]
  fn test_build_marginal_partition_named_model_takes_the_partition_alphabet(
    #[case] representation: Representation,
  ) -> Result<(), Report> {
    let input = helpers::Input::star(&[("A", "ACGT"), ("B", "ACGT"), ("C", "ACGA")])?;

    let reconstruction = build_marginal_partition(
      representation,
      &GtrModel::JC69(JC69Params::default()),
      RateRule::Unit,
      NO_RATE_VARIATION,
      &input.graph,
      Alphabet::new(AlphabetName::AaNoStop)?,
      input.node_inputs.clone(),
      &input.branch_lengths,
      &NoopCancel,
      &NoopProgress,
    )?;

    assert_eq!(20, reconstruction.model().gtr().pi().len());
    Ok(())
  }

  #[test]
  fn test_build_marginal_partition_dense_named_model_reports_missing_leaf_sequence() -> Result<(), Report> {
    let input = helpers::Input::star(&[("A", "ACGT"), ("B", "ACGT")])?;

    let result = build_marginal_partition(
      Representation::Dense,
      &GtrModel::JC69(JC69Params::default()),
      RateRule::Unit,
      NO_RATE_VARIATION,
      &input.graph,
      Alphabet::default(),
      input.node_inputs.clone(),
      &input.branch_lengths,
      &NoopCancel,
      &NoopProgress,
    );

    assert_error!(result, "Leaf sequence not found: 'C'");
    Ok(())
  }

  #[test]
  fn test_build_marginal_partitions_fit_shared_frequencies_jointly() -> Result<(), Report> {
    let first = helpers::Input::star(&[("A", "ACGTAAAC"), ("B", "ACGTAAGC"), ("C", "ACGAAACC")])?;
    let second = helpers::Input::star(&[("A", "GGCTTTGC"), ("B", "GGCTTCGC"), ("C", "GGGTTTGA")])?;
    let model = GtrModel::from(GtrModelName::Infer);
    let frequencies = |shared: SharedParams| -> Result<Vec<Array1<f64>>, Report> {
      let inputs = [&first, &second]
        .into_iter()
        .map(|input| PartitionInput {
          model: &model,
          rate: RateRule::Fitted,
          gamma_categories: NO_RATE_VARIATION,
          inheritance: Inheritance::ALL,
          alphabet: Alphabet::default(),
          nodes: input.node_inputs.clone(),
        })
        .collect();
      let share_groups = vec![ShareGroup {
        members: vec![0, 1],
        params: shared,
        reason: ShareReason::Given { group: 1 },
      }];
      let reconstructions = build_marginal_partitions(
        Representation::Dense,
        inputs,
        &share_groups,
        &first.graph,
        &first.branch_lengths,
        &NoopCancel,
        &NoopProgress,
      )?;
      Ok(
        reconstructions
          .iter()
          .map(|reconstruction| reconstruction.model().gtr().pi().clone())
          .collect(),
      )
    };

    let shared = frequencies(SharedParams {
      frequencies: true,
      ..SharedParams::default()
    })?;
    let own = frequencies(SharedParams::default())?;

    pretty_assert_ulps_eq!(&shared[0], &shared[1], epsilon = 1e-15);
    assert_ne!(own[0], own[1]);
    Ok(())
  }

  #[test]
  fn test_build_marginal_partitions_give_each_partition_its_own_gamma_categories() -> Result<(), Report> {
    let input = helpers::Input::star(&[("A", "ACGTAAAC"), ("B", "ACGTAAGC"), ("C", "ACGAAACC")])?;
    let model = GtrModel::from(GtrModelName::Infer);
    let inputs = [4, 1]
      .into_iter()
      .map(|categories| PartitionInput {
        model: &model,
        rate: RateRule::Fitted,
        gamma_categories: NonZeroUsize::new(categories).unwrap(),
        inheritance: Inheritance::ALL,
        alphabet: Alphabet::default(),
        nodes: input.node_inputs.clone(),
      })
      .collect();

    let reconstructions = build_marginal_partitions(
      Representation::Dense,
      inputs,
      &[],
      &input.graph,
      &input.branch_lengths,
      &NoopCancel,
      &NoopProgress,
    )?;

    let actual = reconstructions
      .iter()
      .map(|reconstruction| reconstruction.model().categories())
      .collect::<Vec<_>>();
    assert_eq!(
      vec![4, 1],
      actual,
      "S5: a rule with K = 1 under a run K = 4 gives its partition no rate variation"
    );
    Ok(())
  }

  mod helpers {
    use crate::alphabet::alphabet::Alphabet;
    use crate::branch_lengths::branch_lengths_or_zero;
    use crate::cancel::NoopCancel;
    use crate::gtr::get_gtr::{JC69Params, jc69};
    use crate::gtr::gtr::GTR;
    use crate::partition::fitch::gtr_inference::infer_gtr_fitch;
    use crate::partition::fitch::passes::create_fitch_partition;
    use crate::progress::NoopProgress;
    use crate::seq::alignment::NodeSeqInput;
    use crate::test_utils::leaf_seq_inputs;
    use eyre::Report;
    use treetime_graph::key_map::{EdgeMap, NodeMap};

    use treetime_graph::graph::Graph;

    use treetime_io::nwk::nwk_read;
    use treetime_primitives::{AlignmentRecord, Seq};

    pub(super) type GtrOracle = fn(&Input) -> Result<GTR, Report>;

    pub(super) struct Input {
      pub(super) graph: Graph,
      pub(super) node_inputs: NodeMap<NodeSeqInput>,
      pub(super) branch_lengths: EdgeMap<f64>,
    }

    impl Input {
      pub(super) fn star(sequences: &[(&str, &str)]) -> Result<Self, Report> {
        let nwk_parsed = nwk_read(b"(A:0.1,B:0.1,C:0.1)root;".as_slice())?;
        let names = nwk_parsed.names.clone();
        let aln = sequences
          .iter()
          .map(|(name, seq)| {
            Ok(AlignmentRecord {
              name: (*name).to_owned(),
              seq: Seq::try_from_str(seq)?,
            })
          })
          .collect::<Result<Vec<_>, Report>>()?;
        let node_inputs = leaf_seq_inputs(&nwk_parsed.graph, &names, aln);
        Ok(Self {
          branch_lengths: branch_lengths_or_zero(&nwk_parsed.branch_lengths),
          graph: nwk_parsed.graph,
          node_inputs,
        })
      }
    }

    pub(super) fn fitch_inferred_gtr(input: &Input) -> Result<GTR, Report> {
      let fitch = create_fitch_partition(
        &input.graph,
        Alphabet::default(),
        input.node_inputs.clone(),
        &NoopCancel,
      )?;
      infer_gtr_fitch(&fitch, &input.graph, &input.branch_lengths, &NoopProgress)
    }

    pub(super) fn fitch_inferred_gtr_unit_rate(input: &Input) -> Result<GTR, Report> {
      let mut gtr = fitch_inferred_gtr(input)?;
      assert!(
        (gtr.mu() - 1.0).abs() > 1e-3,
        "the fitted rate must differ from 1 to tell the rate rules apart"
      );
      gtr.set_mu(1.0)?;
      Ok(gtr)
    }

    pub(super) fn jc69_gtr(_input: &Input) -> Result<GTR, Report> {
      jc69(JC69Params::default())
    }
  }
}
