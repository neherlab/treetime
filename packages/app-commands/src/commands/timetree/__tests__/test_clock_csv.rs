#[cfg(test)]
mod tests {
  use crate::commands::shared::alignment::AlignmentArgs;
  use crate::commands::shared::output_args::{OutputCoreArgs, TimetreeOutputSelection};
  use crate::commands::shared::seed::SeedArgs;
  use crate::commands::timetree::args::{TreetimeTimetreeArgs, TreetimeTimetreeArgsRaw};
  use crate::commands::timetree::run::run_timetree_estimation;
  use app_output::table_output::table_read_file;
  use eyre::Report;
  use helpers::{fixed_rate_intercept, ordinary_least_squares, run_zika, zika_dir};
  use itertools::Itertools;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use std::collections::{BTreeMap, BTreeSet};
  use std::fs;
  use std::path::{Path, PathBuf};
  use treetime::cancel::NoopCancel;
  use treetime::clock::clock_model::ClockModel;
  use treetime::clock::rtt::{ClockDateSource, ClockRegressionResult};
  use treetime::progress::NoopProgress;
  use treetime_io::csv::{default_metadata_delimiters, default_name_candidates};
  use treetime_io::dates_csv::metadata_read_file;
  use treetime_io::nwk::nwk_read_file;
  use treetime_utils::datetime::options::DateParserOptions;
  use treetime_utils::io::json::json_read_file;
  use treetime_utils::{pretty_assert_map_ulps_eq, pretty_assert_relative_eq};

  const UNDATED_TIP: &str = "GZ01|KU820898|2016-02-14|china";

  #[rustfmt::skip]
  #[rstest]
  #[case::refined(         (2, false, None))]
  #[case::rerooted_only(   (0, false, None))]
  #[case::input_root_only( (0, true,  None))]
  #[case::fixed_rate(      (2, false, Some(8e-4)))]
  #[trace]
  fn test_timetree_clock_csv_refits_the_clock_model(
    #[case] (max_iter, keep_root, clock_rate): (usize, bool, Option<f64>),
  ) -> Result<(), Report> {
    let output = tempfile::tempdir()?;
    let (rows, model) = run_zika(output.path(), &zika_dir().join("metadata.tsv"), |raw| {
      raw.max_iter = max_iter;
      raw.rooting.keep_root = keep_root;
      raw.clock_rate = clock_rate;
    })?;

    let points = rows
      .iter()
      .filter(|row| !row.is_outlier)
      .filter_map(|row| row.date.map(|date| (date, row.div)))
      .collect_vec();
    let (rate, intercept) = match clock_rate {
      Some(rate) => (rate, fixed_rate_intercept(&points, rate)),
      None => ordinary_least_squares(&points),
    };

    pretty_assert_relative_eq!(model.clock_rate(), rate, max_relative = 1e-8);
    pretty_assert_relative_eq!(model.intercept(), intercept, max_relative = 1e-8);
    Ok(())
  }

  #[test]
  fn test_timetree_clock_csv_lists_every_tip_with_its_metadata_date() -> Result<(), Report> {
    let output = tempfile::tempdir()?;
    let metadata = zika_dir().join("metadata.tsv");
    let (rows, _) = run_zika(output.path(), &metadata, |_| {})?;

    let tree = nwk_read_file(zika_dir().join("tree.nwk"))?;
    let tips: BTreeSet<String> = tree
      .graph
      .get_leaves()
      .map(|leaf| tree.names[leaf.key()].to_owned())
      .collect();
    let expected_dates: BTreeMap<String, f64> = metadata_read_file(
      &metadata,
      &default_metadata_delimiters(),
      &default_name_candidates(),
      None,
      Some("date"),
    )
    .and_then(|table| table.dates(&DateParserOptions::default()))?
    .rows
    .into_iter()
    .map(|(name, date)| (name, date.expect("zika/20 dates every sample").mean()))
    .collect();

    let listed: BTreeSet<String> = rows.iter().map(|row| row.name.clone()).collect();
    let sources = rows.iter().map(|row| row.date_source).all_equal_value();
    let actual_dates: BTreeMap<String, f64> = rows
      .iter()
      .map(|row| (row.name.clone(), row.date.expect("an input date")))
      .collect();
    assert_eq!(
      (20, tips.clone(), Ok(Some(ClockDateSource::Input))),
      (rows.len(), listed, sources)
    );
    assert_eq!(tips, expected_dates.keys().cloned().collect::<BTreeSet<_>>());
    pretty_assert_map_ulps_eq!(expected_dates, actual_dates, max_ulps = 4);
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::refined(       (2, Some(ClockDateSource::Missing),  false))]
  #[case::rerooted_only( (0, Some(ClockDateSource::Missing),  false))]
  #[trace]
  fn test_timetree_clock_csv_marks_the_date_of_an_undated_tip(
    #[case] (max_iter, source, dated): (usize, Option<ClockDateSource>, bool),
  ) -> Result<(), Report> {
    let output = tempfile::tempdir()?;
    let metadata = output.path().join("metadata.tsv");
    let text = fs::read_to_string(zika_dir().join("metadata.tsv"))?;
    let undated = text
      .lines()
      .map(|line| {
        if line.starts_with(UNDATED_TIP) {
          line
            .split('\t')
            .enumerate()
            .map(|(column, field)| if column == 1 { "" } else { field })
            .join("\t")
        } else {
          line.to_owned()
        }
      })
      .join("\n");
    fs::write(&metadata, undated)?;

    let (rows, _) = run_zika(&output.path().join("out"), &metadata, |raw| raw.max_iter = max_iter)?;

    let row = rows
      .iter()
      .find(|row| row.name == UNDATED_TIP)
      .expect("the undated tip is listed");
    assert_eq!((source, dated), (row.date_source, row.date.is_some()));
    assert!(
      rows
        .iter()
        .filter(|row| row.name != UNDATED_TIP)
        .all(|row| row.date_source == Some(ClockDateSource::Input))
    );
    Ok(())
  }

  mod helpers {
    use super::*;
    use crate::commands::shared::metadata::MetadataArgs;
    use crate::commands::shared::output_args::TimetreeOutputSelectionArgs;
    use crate::commands::shared::tree_input::TreeArgs;
    use treetime_utils::cast::ToF64Exact;

    pub(super) fn run_zika(
      output: &Path,
      metadata: &Path,
      configure: impl FnOnce(&mut TreetimeTimetreeArgsRaw),
    ) -> Result<(Vec<ClockRegressionResult>, ClockModel), Report> {
      let mut raw = TreetimeTimetreeArgsRaw {
        alignment: AlignmentArgs {
          alignment: vec![zika_dir().join("aln.fasta.xz").into()],
        },
        tree: TreeArgs {
          tree: Some(zika_dir().join("tree.nwk")),
        },
        metadata: MetadataArgs {
          metadata: Some(metadata.to_path_buf()),
        },
        output: OutputCoreArgs {
          output_all: Some(output.to_path_buf()),
          ..OutputCoreArgs::default()
        },
        output_selection: TimetreeOutputSelectionArgs {
          output_selection: vec![TimetreeOutputSelection::ClockModel, TimetreeOutputSelection::Rtt],
        },
        seed_args: SeedArgs { seed: Some(7) },
        ..TreetimeTimetreeArgsRaw::default()
      };
      configure(&mut raw);
      let args = TreetimeTimetreeArgs::try_from(raw)?;
      run_timetree_estimation(&args, &NoopCancel, &NoopProgress, &NoopProgress)?;
      let rows = table_read_file(&output.join("timetree.rtt.tsv"))?;
      let model = json_read_file(output.join("timetree.clock-model.json"))?;
      Ok((rows, model))
    }

    pub(super) fn ordinary_least_squares(points: &[(f64, f64)]) -> (f64, f64) {
      let mean = means(points);
      let sxy: f64 = points
        .iter()
        .map(|(t, d)| (t - mean.time) * (d - mean.divergence))
        .sum();
      let sxx: f64 = points.iter().map(|(t, _)| (t - mean.time).powi(2)).sum();
      let rate = sxy / sxx;
      (rate, mean.divergence - rate * mean.time)
    }

    pub(super) fn fixed_rate_intercept(points: &[(f64, f64)], rate: f64) -> f64 {
      let mean = means(points);
      mean.divergence - rate * mean.time
    }

    fn means(points: &[(f64, f64)]) -> Means {
      let n = points.len().to_f64_exact();
      Means {
        time: points.iter().map(|(t, _)| t).sum::<f64>() / n,
        divergence: points.iter().map(|(_, d)| d).sum::<f64>() / n,
      }
    }

    struct Means {
      time: f64,
      divergence: f64,
    }

    pub(super) fn zika_dir() -> PathBuf {
      PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data/zika/20")
    }
  }
}
