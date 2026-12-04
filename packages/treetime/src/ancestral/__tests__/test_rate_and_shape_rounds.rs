#[cfg(test)]
mod tests {
  use crate::ancestral::rates::{Joint, JointStep, Newton, NoNewtonStep, estimate_jointly, newton_round};
  use crate::progress::NoopProgress;
  use crate::test_utils::RecordingLog;
  use eyre::Report;
  use helpers::{ArrowQuadratic, Call, Scripted, wide_bounds};
  use ndarray::array;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use treetime_utils::{make_internal_report, pretty_assert_abs_diff_eq, pretty_assert_relative_eq};

  #[test]
  fn test_rate_and_shape_rounds_newton_round_lands_on_the_minimum_of_an_arrow_quadratic() -> Result<(), Report> {
    let quadratic = ArrowQuadratic::positive_definite();
    let at = quadratic.point(&[0.5, -0.2], 0.4);
    let minimum_of_the_quadratic = array![0.2, -0.5, 0.1];
    let exact_decrease_to_the_minimum = at.costs.iter().sum::<f64>();

    let round = newton_round(
      &at,
      &[true, true],
      &wide_bounds(),
      |u, v| Ok(quadratic.costs(u, v)),
      "group",
      &NoopProgress,
    );

    let Newton::Step(JointStep { to, predicted_gain }) = round else {
      return Err(make_internal_report!("The Newton round took no step: {round:?}"));
    };
    pretty_assert_abs_diff_eq!(minimum_of_the_quadratic, array![to.u[0], to.u[1], to.v], epsilon = 1e-9);
    pretty_assert_relative_eq!(exact_decrease_to_the_minimum, predicted_gain, max_relative = 1e-9);
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::saddle(                 ArrowQuadratic::saddle(),                   NoNewtonStep::NotPositiveDefinite)]
  #[case::negative_rate_curvature(ArrowQuadratic::negative_rate_curvature(),  NoNewtonStep::NotPositiveDefinite)]
  #[case::infinite_shape_sample(  ArrowQuadratic::infinite_above_shape(0.4005), NoNewtonStep::NotFinite)]
  #[trace]
  fn test_rate_and_shape_rounds_newton_round_takes_no_step_without_a_positive_definite_finite_model(
    #[case] quadratic: ArrowQuadratic,
    #[case] reason: NoNewtonStep,
  ) {
    let at = quadratic.point(&[0.5, -0.2], 0.4);

    let round = newton_round(
      &at,
      &[true, true],
      &wide_bounds(),
      |u, v| Ok(quadratic.costs(u, v)),
      "group",
      &NoopProgress,
    );

    assert_eq!(Newton::NoStep(reason), round);
  }

  #[test]
  fn test_rate_and_shape_rounds_a_newton_round_without_a_step_is_followed_by_a_coordinate_round_in_the_same_round()
  -> Result<(), Report> {
    let scripted = Scripted::new(&[1.0, 1e-4], &[None]);
    let expected = (
      Joint {
        state: 1.0001,
        rounds: 2,
      },
      vec![Call::Coordinate, Call::Newton, Call::Coordinate],
    );

    let joint = estimate_jointly(&scripted, 0.0, "group", &NoopProgress)?;

    assert_eq!(expected, (joint, scripted.calls()));
    Ok(())
  }

  #[test]
  fn test_rate_and_shape_rounds_end_only_after_a_coordinate_round_that_follows_a_small_newton_gain()
  -> Result<(), Report> {
    let scripted = Scripted::new(&[1.0, 1e-2, 1e-4], &[Some(5e-4), Some(5e-4)]);
    let expected = (
      vec![
        Call::Coordinate,
        Call::Newton,
        Call::Coordinate,
        Call::Newton,
        Call::Coordinate,
      ],
      5,
    );

    let joint = estimate_jointly(&scripted, 0.0, "group", &NoopProgress)?;

    assert_eq!(expected, (scripted.calls(), joint.rounds));
    Ok(())
  }

  #[test]
  fn test_rate_and_shape_rounds_stop_after_the_last_round_with_a_warning() -> Result<(), Report> {
    let scripted = Scripted::new(&[1e-2; 20], &[Some(1e-2); 20]);
    let log = RecordingLog::default();
    let expected = (
      20,
      vec![
        "Partition 1, Partition 2: the mixture log likelihood still rose by more than 0.001 in round 20, the last \
         round, so the rates and gamma shape may not be a joint optimum"
          .to_owned(),
      ],
    );

    let joint = estimate_jointly(&scripted, 0.0, "Partition 1, Partition 2", &log)?;

    assert_eq!(expected, (joint.rounds, log.warnings()));
    Ok(())
  }

  #[test]
  fn test_rate_and_shape_rounds_keep_the_state_before_a_round_that_lowers_the_objective() -> Result<(), Report> {
    let scripted = Scripted::new(&[1.0, -1e-2], &[None]);
    let log = RecordingLog::default();
    let expected = (
      Joint { state: 1.0, rounds: 2 },
      vec![
        "Partition 1: round 2 lowered the mixture log likelihood from 1.000000 to 0.990000, so the estimate keeps \
         the rates and gamma shape from before that round"
          .to_owned(),
      ],
    );

    let joint = estimate_jointly(&scripted, 0.0, "Partition 1", &log)?;

    assert_eq!(expected, (joint, log.warnings()));
    Ok(())
  }

  mod helpers {
    use crate::ancestral::rates::{JointBounds, JointPoint, JointRounds, Newton, NoNewtonStep};
    use crate::gtr::gamma_shape::shape_range;
    use crate::gtr::refinement::ln_rate_range;
    use eyre::Report;
    use itertools::izip;
    use std::cell::{Cell, RefCell};
    use treetime_utils::make_internal_report;

    #[derive(Clone, Copy, Debug)]
    pub(super) struct ArrowQuadratic {
      members: [Member; 2],
      shape_optimum: f64,
      infinite_above_shape: f64,
    }

    impl ArrowQuadratic {
      pub(super) const fn positive_definite() -> Self {
        Self::with_shape_curvatures([10.0, 5.0], [200.0, 50.0])
      }

      pub(super) const fn saddle() -> Self {
        Self::with_shape_curvatures([1.0, 1.0], [200.0, 50.0])
      }

      pub(super) const fn negative_rate_curvature() -> Self {
        Self::with_shape_curvatures([10.0, 5.0], [-200.0, 50.0])
      }

      pub(super) const fn infinite_above_shape(shape: f64) -> Self {
        Self {
          infinite_above_shape: shape,
          ..Self::positive_definite()
        }
      }

      const fn with_shape_curvatures(shape_curvatures: [f64; 2], rate_curvatures: [f64; 2]) -> Self {
        Self {
          members: [
            Member {
              rate_curvature: rate_curvatures[0],
              coupling: 30.0,
              shape_curvature: shape_curvatures[0],
              rate_optimum: 0.2,
            },
            Member {
              rate_curvature: rate_curvatures[1],
              coupling: -20.0,
              shape_curvature: shape_curvatures[1],
              rate_optimum: -0.5,
            },
          ],
          shape_optimum: 0.1,
          infinite_above_shape: f64::INFINITY,
        }
      }

      pub(super) fn costs(&self, u: &[f64], v: f64) -> Vec<f64> {
        let dv = v - self.shape_optimum;
        izip!(&self.members, u)
          .map(|(member, &u)| {
            if v > self.infinite_above_shape {
              return f64::INFINITY;
            }
            let du = u - member.rate_optimum;
            0.5 * member.rate_curvature * du * du + member.coupling * du * dv + 0.5 * member.shape_curvature * dv * dv
          })
          .collect()
      }

      pub(super) fn point(&self, u: &[f64], v: f64) -> JointPoint {
        JointPoint {
          u: u.to_vec(),
          v,
          costs: self.costs(u, v),
        }
      }
    }

    #[derive(Clone, Copy, Debug)]
    struct Member {
      rate_curvature: f64,
      coupling: f64,
      shape_curvature: f64,
      rate_optimum: f64,
    }

    pub(super) fn wide_bounds() -> JointBounds {
      JointBounds {
        u: vec![ln_rate_range(1.0), ln_rate_range(1.0)],
        v: shape_range(),
      }
    }

    #[derive(Clone, Copy, Debug, PartialEq, Eq)]
    pub(super) enum Call {
      Coordinate,
      Newton,
    }

    pub(super) struct Scripted {
      coordinate_gains: Vec<f64>,
      newton_gains: Vec<Option<f64>>,
      calls: RefCell<Vec<Call>>,
      coordinate_calls: Cell<usize>,
      newton_calls: Cell<usize>,
    }

    impl Scripted {
      pub(super) fn new(coordinate_gains: &[f64], newton_gains: &[Option<f64>]) -> Self {
        Self {
          coordinate_gains: coordinate_gains.to_vec(),
          newton_gains: newton_gains.to_vec(),
          calls: RefCell::new(vec![]),
          coordinate_calls: Cell::new(0),
          newton_calls: Cell::new(0),
        }
      }

      pub(super) fn calls(&self) -> Vec<Call> {
        self.calls.borrow().clone()
      }
    }

    impl JointRounds for Scripted {
      type State = f64;

      fn log_lh(&self, state: &f64) -> f64 {
        *state
      }

      fn coordinate(&self, state: &f64) -> Result<f64, Report> {
        self.calls.borrow_mut().push(Call::Coordinate);
        let call = self.coordinate_calls.replace(self.coordinate_calls.get() + 1);
        let gain = self
          .coordinate_gains
          .get(call)
          .ok_or_else(|| make_internal_report!("No coordinate round {call} in the script"))?;
        Ok(state + gain)
      }

      fn newton(&self, state: &f64) -> Result<Newton<f64>, Report> {
        self.calls.borrow_mut().push(Call::Newton);
        let call = self.newton_calls.replace(self.newton_calls.get() + 1);
        let gain = self
          .newton_gains
          .get(call)
          .ok_or_else(|| make_internal_report!("No Newton round {call} in the script"))?;
        Ok(gain.map_or(Newton::NoStep(NoNewtonStep::NotPositiveDefinite), |gain| {
          Newton::Step(state + gain)
        }))
      }

      fn evaluations(&self) -> usize {
        self.calls.borrow().len()
      }
    }
  }
}
