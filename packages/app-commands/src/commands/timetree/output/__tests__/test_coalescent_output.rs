#[cfg(test)]
mod tests {
  use eyre::Report;
  use helpers::{converged_fit, unfinished_fit};
  use ndarray::{array, aview1};
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use treetime::timetree::coalescent::{
    CoalescentInputs, CoalescentOutput, CoalescentOutputMode, CoalescentSegmentRow, CoalescentSolve, Estimate,
    SegmentInterval,
  };
  use treetime_io::csv::TableFormat;
  use treetime_utils::assert_error;
  use treetime_utils::io::json::{JsonPretty, json_write_str};

  const GEN_PER_YEAR: f64 = 50.0;

  #[test]
  fn test_coalescent_output_rows_map_rich_to_flat() -> Result<(), Report> {
    let output = CoalescentOutput::new(
      CoalescentInputs {
        mode: CoalescentOutputMode::Skyline,
        n_points: None,
        stiffness: None,
        gen_per_year: GEN_PER_YEAR,
        confidence_n_std: Some(2.0),
      },
      &CoalescentSolve {
        segment_boundaries: &[0.0, 5.0, 10.0],
        tc_values: &[2.0, 3.0],
        fit: Some(&converged_fit(array![1.0, 1.5], array![4.0, 6.0])),
      },
    )?;

    assert_eq!(
      vec![0, 1],
      output.outputs.segments.iter().map(|s| s.index).collect::<Vec<_>>()
    );

    let expected = vec![
      CoalescentSegmentRow {
        index: 1,
        segment_start: 0.0,
        segment_end: 5.0,
        tc_value: 2.0,
        tc_lower: Some(1.0),
        tc_upper: Some(4.0),
        ne_value: 100.0,
        ne_lower: Some(50.0),
        ne_upper: Some(200.0),
        converged: Some(true),
      },
      CoalescentSegmentRow {
        index: 2,
        segment_start: 5.0,
        segment_end: 10.0,
        tc_value: 3.0,
        tc_lower: Some(1.5),
        tc_upper: Some(6.0),
        ne_value: 150.0,
        ne_lower: Some(75.0),
        ne_upper: Some(300.0),
        converged: Some(true),
      },
    ];
    assert_eq!(expected, output.rows());
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::usable(            (1.0, 4.0),           (Some(1.0), Some(4.0),   Some(50.0), Some(200.0)))]
  #[case::tc_lower_zero(     (0.0, 4.0),           (None,      Some(4.0),   None,       Some(200.0)))]
  #[case::tc_upper_infinite( (1.0, f64::INFINITY), (Some(1.0), None,        Some(50.0), None))]
  #[case::ne_upper_overflow( (1.0, 1e307),         (Some(1.0), Some(1e307), Some(50.0), None))]
  #[trace]
  fn test_coalescent_output_leaves_out_each_unusable_limit(
    #[case] (tc_lower, tc_upper): (f64, f64),
    #[case] limits: (Option<f64>, Option<f64>, Option<f64>, Option<f64>),
  ) -> Result<(), Report> {
    let output = CoalescentOutput::new(
      CoalescentInputs {
        mode: CoalescentOutputMode::Skyline,
        n_points: None,
        stiffness: None,
        gen_per_year: GEN_PER_YEAR,
        confidence_n_std: Some(2.0),
      },
      &CoalescentSolve {
        segment_boundaries: &[0.0, 10.0],
        tc_values: &[2.0],
        fit: Some(&converged_fit(array![tc_lower], array![tc_upper])),
      },
    )?;

    let (expected_tc_lower, expected_tc_upper, expected_ne_lower, expected_ne_upper) = limits;
    let expected = vec![CoalescentSegmentRow {
      index: 1,
      segment_start: 0.0,
      segment_end: 10.0,
      tc_value: 2.0,
      tc_lower: expected_tc_lower,
      tc_upper: expected_tc_upper,
      ne_value: 100.0,
      ne_lower: expected_ne_lower,
      ne_upper: expected_ne_upper,
      converged: Some(true),
    }];
    assert_eq!(expected, output.rows());
    Ok(())
  }

  #[test]
  fn test_coalescent_output_marks_an_unfinished_fit_and_leaves_out_its_limits() -> Result<(), Report> {
    let output = CoalescentOutput::new(
      CoalescentInputs {
        mode: CoalescentOutputMode::Skyline,
        n_points: None,
        stiffness: None,
        gen_per_year: GEN_PER_YEAR,
        confidence_n_std: Some(2.0),
      },
      &CoalescentSolve {
        segment_boundaries: &[0.0, 10.0],
        tc_values: &[2.0],
        fit: Some(&unfinished_fit()),
      },
    )?;

    let expected = vec![CoalescentSegmentRow {
      index: 1,
      segment_start: 0.0,
      segment_end: 10.0,
      tc_value: 2.0,
      tc_lower: None,
      tc_upper: None,
      ne_value: 100.0,
      ne_lower: None,
      ne_upper: None,
      converged: Some(false),
    }];
    assert_eq!(expected, output.rows());
    Ok(())
  }

  #[test]
  fn test_coalescent_output_fixed_has_no_band() -> Result<(), Report> {
    let output = CoalescentOutput::new(
      CoalescentInputs {
        mode: CoalescentOutputMode::Fixed,
        n_points: None,
        stiffness: None,
        gen_per_year: GEN_PER_YEAR,
        confidence_n_std: None,
      },
      &CoalescentSolve {
        segment_boundaries: &[0.0, 10.0],
        tc_values: &[2.0],
        fit: None,
      },
    )?;

    let segment = &output.outputs.segments[0];
    assert_eq!(SegmentInterval { start: 0.0, end: 10.0 }, segment.segment);
    assert_eq!(Estimate::point(2.0), segment.tc);
    assert_eq!(Estimate::point(100.0), segment.ne);
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::fixed_one_segment(   CoalescentOutputMode::Fixed,    &[0.0, 10.0],            &[2.0],           None,                                          1)]
  #[case::constant_one_segment(CoalescentOutputMode::Constant, &[0.0, 10.0],            &[2.0],           Some((&[1.0][..], &[4.0][..])),                1)]
  #[case::skyline_three(       CoalescentOutputMode::Skyline,  &[0.0, 3.0, 6.0, 9.0],   &[2.0, 3.0, 4.0], Some((&[1.0, 1.0, 1.0][..], &[4.0, 5.0, 6.0][..])), 3)]
  #[trace]
  fn test_coalescent_output_segment_count(
    #[case] mode: CoalescentOutputMode,
    #[case] boundaries: &[f64],
    #[case] tc_values: &[f64],
    #[case] band: Option<(&[f64], &[f64])>,
    #[case] expected_rows: usize,
  ) -> Result<(), Report> {
    let fit = band.map(|(lower, upper)| converged_fit(aview1(lower).to_owned(), aview1(upper).to_owned()));
    let output = CoalescentOutput::new(
      CoalescentInputs {
        mode,
        n_points: None,
        stiffness: None,
        gen_per_year: GEN_PER_YEAR,
        confidence_n_std: band.map(|_| 2.0),
      },
      &CoalescentSolve {
        segment_boundaries: boundaries,
        tc_values,
        fit: fit.as_ref(),
      },
    )?;
    assert_eq!(expected_rows, output.rows().len());
    Ok(())
  }

  #[test]
  fn test_coalescent_output_json_renames_keys() -> Result<(), Report> {
    let output = CoalescentOutput::new(
      CoalescentInputs {
        mode: CoalescentOutputMode::Constant,
        n_points: None,
        stiffness: None,
        gen_per_year: GEN_PER_YEAR,
        confidence_n_std: Some(2.0),
      },
      &CoalescentSolve {
        segment_boundaries: &[0.0, 10.0],
        tc_values: &[2.0],
        fit: Some(&converged_fit(array![1.0], array![4.0])),
      },
    )?;

    let json = json_write_str(&output, JsonPretty(true))?;
    assert!(json.contains("\"inputs\""));
    assert!(json.contains("\"outputs\""));
    assert!(json.contains("\"segments\""));
    assert!(json.contains("\"T_c\""));
    assert!(json.contains("\"N_e\""));
    assert!(!json.contains("\"tc\""));
    assert!(!json.contains("\"ne\""));
    Ok(())
  }

  #[test]
  fn test_coalescent_output_json_fixed_omits_band_keys() -> Result<(), Report> {
    let output = CoalescentOutput::new(
      CoalescentInputs {
        mode: CoalescentOutputMode::Fixed,
        n_points: None,
        stiffness: None,
        gen_per_year: GEN_PER_YEAR,
        confidence_n_std: None,
      },
      &CoalescentSolve {
        segment_boundaries: &[0.0, 10.0],
        tc_values: &[2.0],
        fit: None,
      },
    )?;

    let json = json_write_str(&output, JsonPretty(true))?;
    assert!(!json.contains("\"lower\""));
    assert!(!json.contains("\"upper\""));
    assert!(!json.contains("\"confidence_n_std\""));
    assert!(!json.contains("\"n_points\""));
    assert!(!json.contains("\"stiffness\""));
    assert!(!json.contains("\"log_likelihood\""));
    Ok(())
  }

  #[test]
  fn test_coalescent_output_json_skyline_records_grid_and_likelihood() -> Result<(), Report> {
    let output = CoalescentOutput::new(
      CoalescentInputs {
        mode: CoalescentOutputMode::Skyline,
        n_points: Some(3),
        stiffness: Some(2.0),
        confidence_n_std: Some(2.0),
        gen_per_year: GEN_PER_YEAR,
      },
      &CoalescentSolve {
        segment_boundaries: &[0.0, 3.0, 6.0, 9.0],
        tc_values: &[2.0, 3.0, 4.0],
        fit: Some(&converged_fit(array![1.0, 1.0, 1.0], array![4.0, 5.0, 6.0])),
      },
    )?;

    let json = json_write_str(&output, JsonPretty(true))?;
    assert!(json.contains("\"n_points\": 3"));
    assert!(json.contains("\"stiffness\": 2.0"));
    assert!(json.contains("\"log_likelihood\": -12.5"));

    let csv = helpers::table(&output, TableFormat::Csv)?;
    assert!(!csv.contains("n_points"));
    assert!(!csv.contains("stiffness"));
    assert!(!csv.contains("log_likelihood"));
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::csv(TableFormat::Csv, "index,segment.start,segment.end,T_c.value,T_c.lower,T_c.upper,N_e.value,N_e.lower,N_e.upper,converged")]
  #[case::tsv(TableFormat::Tsv, "index\tsegment.start\tsegment.end\tT_c.value\tT_c.lower\tT_c.upper\tN_e.value\tN_e.lower\tN_e.upper\tconverged")]
  #[trace]
  fn test_coalescent_output_delimited_headers_are_dotted(
    #[case] format: TableFormat,
    #[case] expected_header: &str,
  ) -> Result<(), Report> {
    let output = CoalescentOutput::new(
      CoalescentInputs {
        mode: CoalescentOutputMode::Constant,
        n_points: None,
        stiffness: None,
        gen_per_year: GEN_PER_YEAR,
        confidence_n_std: Some(2.0),
      },
      &CoalescentSolve {
        segment_boundaries: &[0.0, 10.0],
        tc_values: &[2.0],
        fit: Some(&converged_fit(array![1.0], array![4.0])),
      },
    )?;

    let serialized = helpers::table(&output, format)?;
    let header = serialized.lines().next().unwrap();
    assert_eq!(expected_header, header);
    Ok(())
  }

  #[test]
  fn test_coalescent_output_delimited_rows_are_1_based_with_empty_band() -> Result<(), Report> {
    let constant = CoalescentOutput::new(
      CoalescentInputs {
        mode: CoalescentOutputMode::Constant,
        n_points: None,
        stiffness: None,
        gen_per_year: GEN_PER_YEAR,
        confidence_n_std: Some(2.0),
      },
      &CoalescentSolve {
        segment_boundaries: &[0.0, 10.0],
        tc_values: &[2.0],
        fit: Some(&converged_fit(array![1.0], array![4.0])),
      },
    )?;
    let csv = helpers::table(&constant, TableFormat::Csv)?;
    assert_eq!(
      "1,0.0,10.0,2.0,1.0,4.0,100.0,50.0,200.0,true",
      csv.lines().nth(1).unwrap()
    );

    let fixed = CoalescentOutput::new(
      CoalescentInputs {
        mode: CoalescentOutputMode::Fixed,
        n_points: None,
        stiffness: None,
        gen_per_year: GEN_PER_YEAR,
        confidence_n_std: None,
      },
      &CoalescentSolve {
        segment_boundaries: &[0.0, 10.0],
        tc_values: &[2.0],
        fit: None,
      },
    )?;
    let csv = helpers::table(&fixed, TableFormat::Csv)?;
    assert_eq!("1,0.0,10.0,2.0,,,100.0,,,", csv.lines().nth(1).unwrap());
    Ok(())
  }

  #[test]
  fn test_coalescent_output_rejects_boundary_length_mismatch() {
    let result = CoalescentOutput::new(
      CoalescentInputs {
        mode: CoalescentOutputMode::Skyline,
        n_points: None,
        stiffness: None,
        gen_per_year: GEN_PER_YEAR,
        confidence_n_std: Some(2.0),
      },
      &CoalescentSolve {
        segment_boundaries: &[0.0, 5.0],
        tc_values: &[2.0, 3.0],
        fit: None,
      },
    );
    assert_error!(
      result,
      "Coalescent output expects 3 segment boundaries for 2 segment(s), got 2"
    );
  }

  #[test]
  fn test_coalescent_output_rejects_band_length_mismatch() {
    let result = CoalescentOutput::new(
      CoalescentInputs {
        mode: CoalescentOutputMode::Skyline,
        n_points: None,
        stiffness: None,
        gen_per_year: GEN_PER_YEAR,
        confidence_n_std: Some(2.0),
      },
      &CoalescentSolve {
        segment_boundaries: &[0.0, 5.0, 10.0],
        tc_values: &[2.0, 3.0],
        fit: Some(&converged_fit(array![1.0], array![4.0, 6.0])),
      },
    );
    assert_error!(
      result,
      "Coalescent band bounds must have one entry per segment (2), got lower=1, upper=2"
    );
  }

  mod helpers {
    use eyre::Report;
    use ndarray::Array1;
    use treetime::coalescent::skyline::{FitOutcome, SkylineFit, TcBand};
    use treetime::timetree::coalescent::CoalescentOutput;
    use treetime_io::csv::{CsvWriter, TableFormat};
    use treetime_primitives::LogLh;

    const LOG_LIKELIHOOD: f64 = -12.5;

    pub(super) fn converged_fit(lower: Array1<f64>, upper: Array1<f64>) -> SkylineFit {
      SkylineFit {
        log_likelihood: LogLh::new(LOG_LIKELIHOOD),
        outcome: FitOutcome::Converged(TcBand { lower, upper }),
      }
    }

    pub(super) fn unfinished_fit() -> SkylineFit {
      SkylineFit {
        log_likelihood: LogLh::new(LOG_LIKELIHOOD),
        outcome: FitOutcome::Unfinished,
      }
    }

    pub(super) fn table(output: &CoalescentOutput, format: TableFormat) -> Result<String, Report> {
      let mut buf = Vec::new();
      let mut csv = CsvWriter::new(&mut buf, format);
      output.rows().iter().try_for_each(|row| csv.write_row(row))?;
      csv.into_inner()?;
      Ok(String::from_utf8(buf)?)
    }
  }
}
