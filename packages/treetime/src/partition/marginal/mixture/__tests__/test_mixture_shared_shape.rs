#[cfg(test)]
mod tests {
  use crate::cancel::NoopCancel;
  use crate::gtr::gamma::{GammaRates, INITIAL_GAMMA_SHAPE};
  use crate::gtr::partition_model::PartitionModel;
  use crate::gtr::shared_params::SharedParams;
  use crate::partition::marginal::mixture::__tests__::fixtures::tests::helpers::{
    Fixture, GAP_FREE, LONG_BRANCHES, MISSING_DATA, scaled_fixture,
  };
  use crate::partition::marginal::reconstruction::DenseReconstruction;
  use crate::partition::set::PartitionSet;
  use crate::partition::share::{ShareGroup, ShareReason, shape_group_of};
  use crate::pretty_assert_ulps_eq;
  use crate::progress::NoopProgress;
  use crate::test_utils::make_nonuniform_gtr;
  use eyre::Report;
  use itertools::{Itertools, izip};
  use ndarray::{Array1, array};

  #[test]
  fn test_partitions_with_identical_data_that_share_the_shape_get_the_shape_of_one_partition() -> Result<(), Report> {
    let fixture = scaled_fixture(&GAP_FREE, LONG_BRANCHES)?;
    let model = PartitionModel::new(make_nonuniform_gtr()?, GammaRates::new(4, INITIAL_GAMMA_SHAPE)?);
    let reconstruction = |shared: bool| {
      DenseReconstruction::seeded(
        fixture.dense.clone(),
        model.clone().with_shape_group(shared.then_some(0)),
      )
    };

    let single = PartitionSet::Dense(vec![reconstruction(false)]).estimate_gamma_shapes(
      &fixture.graph,
      &fixture.branch_lengths,
      &NoopCancel,
      &NoopProgress,
    )?;
    let pair = PartitionSet::Dense(vec![reconstruction(true), reconstruction(true)]).estimate_gamma_shapes(
      &fixture.graph,
      &fixture.branch_lengths,
      &NoopCancel,
      &NoopProgress,
    )?;

    let shape = |set: &PartitionSet, index: usize| {
      set
        .iter()
        .nth(index)
        .and_then(|partition| partition.model().gamma().shape())
    };
    let expected = shape(&single, 0).expect("the single partition has a gamma shape");
    let actual = array![
      shape(&pair, 0).expect("the first partition has a gamma shape"),
      shape(&pair, 1).expect("the second partition has a gamma shape")
    ];
    pretty_assert_ulps_eq!(&array![expected, expected], &actual, epsilon = 1e-12);
    Ok(())
  }

  #[test]
  fn test_partitions_that_share_the_shape_get_one_shape_and_others_their_own() -> Result<(), Report> {
    let first = scaled_fixture(&GAP_FREE, LONG_BRANCHES)?;
    let second = scaled_fixture(&MISSING_DATA, LONG_BRANCHES)?;
    let model = PartitionModel::new(make_nonuniform_gtr()?, GammaRates::new(4, INITIAL_GAMMA_SHAPE)?);
    let estimate = |shared: bool| -> Result<(f64, f64), Report> {
      let set = PartitionSet::Dense(vec![
        DenseReconstruction::seeded(first.dense.clone(), model.clone().with_shape_group(shared.then_some(0))),
        DenseReconstruction::seeded(
          second.dense.clone(),
          model.clone().with_shape_group(shared.then_some(0)),
        ),
      ])
      .estimate_gamma_shapes(&first.graph, &first.branch_lengths, &NoopCancel, &NoopProgress)?;
      let shapes = set
        .iter()
        .map(|partition| {
          partition
            .model()
            .gamma()
            .shape()
            .expect("every partition has a gamma shape")
        })
        .collect_vec();
      Ok((shapes[0], shapes[1]))
    };

    let (shared_first, shared_second) = estimate(true)?;
    let (own_first, own_second) = estimate(false)?;

    pretty_assert_ulps_eq!(shared_first, shared_second, epsilon = 1e-15);
    assert!(
      (own_first - own_second).abs() > 1e-3,
      "partitions with different data and their own shapes got {own_first} and {own_second}"
    );
    Ok(())
  }

  #[test]
  fn test_two_disjoint_shape_groups_each_get_the_shape_of_the_group_fitted_alone() -> Result<(), Report> {
    let first = scaled_fixture(&GAP_FREE, LONG_BRANCHES)?;
    let second = scaled_fixture(&MISSING_DATA, LONG_BRANCHES)?;
    let model = PartitionModel::new(make_nonuniform_gtr()?, GammaRates::new(4, INITIAL_GAMMA_SHAPE)?);
    let shape_group = |members: Vec<usize>| ShareGroup {
      members,
      params: SharedParams {
        gamma_shape: true,
        ..SharedParams::default()
      },
      reason: ShareReason::Given { group: 1 },
    };
    let estimate = |data: &[&Fixture], groups: &[ShareGroup]| -> Result<Array1<f64>, Report> {
      let set = PartitionSet::Dense(
        izip!(0.., data)
          .map(|(index, fixture)| {
            DenseReconstruction::seeded(
              fixture.dense.clone(),
              model.clone().with_shape_group(shape_group_of(groups, index)),
            )
          })
          .collect(),
      )
      .estimate_gamma_shapes(&first.graph, &first.branch_lengths, &NoopCancel, &NoopProgress)?;
      Ok(
        set
          .iter()
          .map(|partition| {
            partition
              .model()
              .gamma()
              .shape()
              .expect("every partition has a gamma shape")
          })
          .collect(),
      )
    };

    let first_alone = estimate(&[&first, &first], &[shape_group(vec![0, 1])])?;
    let second_alone = estimate(&[&second, &second], &[shape_group(vec![0, 1])])?;
    let actual = estimate(
      &[&first, &second, &first, &second],
      &[shape_group(vec![0, 2]), shape_group(vec![1, 3])],
    )?;

    let expected = array![first_alone[0], second_alone[0], first_alone[0], second_alone[0]];
    pretty_assert_ulps_eq!(&expected, &actual, epsilon = 1e-12);
    Ok(())
  }
}
