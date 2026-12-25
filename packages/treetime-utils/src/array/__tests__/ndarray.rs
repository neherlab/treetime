#[cfg(test)]
mod tests {
  #![expect(
    clippy::excessive_precision,
    reason = "expected values keep all digits of the oracle"
  )]

  use crate::array::ndarray::{cumsum_axis, min_or, outer};
  use crate::{assert_error, pretty_assert_ulps_eq};
  use eyre::Report;
  use ndarray::{Array1, Array2, Axis, array};
  use rstest::rstest;
  use std::sync::LazyLock;

  static INPUT: LazyLock<Array2<f64>> = LazyLock::new(|| {
    array![
      [0.19356424, 0.25224431, 0.21259213, 0.19217803, 0.14942128],
      [0.19440831, 0.13170981, 0.26841564, 0.29005381, 0.11541244],
      [0.27439982, 0.18330691, 0.19687558, 0.32079767, 0.02462001],
      [0.03366488, 0.00781195, 0.32170632, 0.30066296, 0.33615390],
      [0.31185458, 0.25466645, 0.14705881, 0.24872985, 0.03769030],
      [0.24016971, 0.05380214, 0.35454510, 0.19585567, 0.15562739],
      [0.12705805, 0.37184099, 0.21907519, 0.27300161, 0.00902417],
    ]
  });

  #[rstest]
  fn test_cumsum_axis_accumulates_down_rows() {
    let expected = array![
      [0.19356424, 0.25224431, 0.21259213, 0.19217803, 0.14942128],
      [0.38797255, 0.38395412, 0.48100777, 0.48223184, 0.26483372],
      [0.66237237, 0.56726103, 0.67788335, 0.80302951, 0.28945373],
      [0.69603725, 0.57507298, 0.99958967, 1.10369247, 0.62560763],
      [1.00789183, 0.82973943, 1.14664848, 1.35242232, 0.66329793],
      [1.24806154, 0.88354157, 1.50119358, 1.54827799, 0.81892532],
      [1.37511959, 1.25538256, 1.72026877, 1.82127960, 0.82794949],
    ];

    pretty_assert_ulps_eq!(expected, cumsum_axis(&INPUT, Axis(0)));
  }

  #[rstest]
  fn test_cumsum_axis_accumulates_along_columns() {
    let expected = array![
      [0.19356424, 0.44580855, 0.65840068, 0.85057871, 0.99999999],
      [0.19440831, 0.32611812, 0.59453376, 0.88458757, 1.00000001],
      [0.27439982, 0.45770673, 0.65458231, 0.97537998, 0.99999999],
      [0.03366488, 0.04147683, 0.36318315, 0.66384611, 1.00000001],
      [0.31185458, 0.56652103, 0.71357984, 0.96230969, 0.99999999],
      [0.24016971, 0.29397185, 0.64851695, 0.84437262, 1.00000001],
      [0.12705805, 0.49889904, 0.71797423, 0.99097584, 1.00000001],
    ];

    pretty_assert_ulps_eq!(expected, cumsum_axis(&INPUT, Axis(1)));
  }

  #[rstest]
  fn test_outer_multiplies_every_pair() -> Result<(), Report> {
    let expected = array![
      [-0.0, -0.0, 0.0, 0.0, 0.0],
      [-2.0, -1.0, 0.0, 1.0, 2.0],
      [-4.0, -2.0, 0.0, 2.0, 4.0],
      [-6.0, -3.0, 0.0, 3.0, 6.0],
      [-8.0, -4.0, 0.0, 4.0, 8.0]
    ];
    pretty_assert_ulps_eq!(
      expected,
      outer(&array![0.0, 1.0, 2.0, 3.0, 4.0], &array![-2.0, -1.0, 0.0, 1.0, 2.0])?
    );
    Ok(())
  }

  #[test]
  fn test_outer_is_transposed_when_operands_swap() {
    let pi = array![0.14873251, 0.24050277, 0.31232323, 0.29844148];
    let ti = array![1.98000002, 2.94500003, 2.51500002, 2.64000002];
    #[rustfmt::skip]
    let expected_outer_pi_ti = array![
      [0.29449037277465023, 0.43801724641197537, 0.37406226562465020, 0.39265382937465020],
      [0.47619548941005540, 0.70828066486508310, 0.60486447136005540, 0.63492731761005540],
      [0.61840000164646470, 0.91979192171969690, 0.78549292969646470, 0.82453333344646460],
      [0.59091413636882960, 0.87891016755324440, 0.75058032816882960, 0.78788551316882960],
    ];
    #[rustfmt::skip]
    let expected_outer_ti_pi = array![
      [0.29449037277465023, 0.47619548941005540, 0.61840000164646470, 0.59091413636882960],
      [0.43801724641197537, 0.70828066486508310, 0.91979192171969690, 0.87891016755324440],
      [0.37406226562465020, 0.60486447136005540, 0.78549292969646470, 0.75058032816882960],
      [0.39265382937465020, 0.63492731761005540, 0.82453333344646460, 0.78788551316882960],
    ];
    let result_outer_pi_ti = outer(&pi, &ti).unwrap();
    let result_outer_ti_pi = outer(&ti, &pi).unwrap();
    pretty_assert_ulps_eq!(expected_outer_pi_ti, result_outer_pi_ti, max_ulps = 4);
    pretty_assert_ulps_eq!(expected_outer_ti_pi, result_outer_ti_pi, max_ulps = 4);
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::finite(array![2.0, 1.0, 3.0], 1.0)]
  #[case::empty( array![],              9.0)]
  #[trace]
  fn test_min_or_returns_minimum_or_default_for_empty(#[case] input: Array1<f64>, #[case] expected: f64) {
    pretty_assert_ulps_eq!(expected, min_or(&input, 9.0).unwrap(), max_ulps = 0);
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::nan_first(array![f64::NAN, 1.0])]
  #[case::nan_last( array![1.0, f64::NAN])]
  #[trace]
  fn test_min_or_rejects_nan(#[case] input: Array1<f64>) {
    assert_error!(min_or(&input, 9.0), "The minimum of the array is undefined: the array holds NaN");
  }
}
