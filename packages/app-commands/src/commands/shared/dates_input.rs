use crate::commands::shared::input_warnings::warn_duplicate_names;
use crate::commands::shared::metadata::MetadataInput;
use eyre::{Report, WrapErr};
use itertools::Itertools;
use std::path::PathBuf;
use treetime::progress::{LogSink, RunWarning, RunWarningKind};
use treetime::progress_warn;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::NodeMap;
use treetime_graph::node_names::NodeNames;
use treetime_graph::pair_by_name::pair_by_name;
use treetime_io::dates_csv::{DateConstraint, InvalidDateCell, MetadataDates, metadata_read_file};
use treetime_utils::datetime::options::{DateFormat, DateParserOptions};
use treetime_utils::fmt::string::name_list;
use treetime_utils::make_error;

const UNMATCHED_NAMES_SHOWN: usize = 10;

pub(crate) fn read_input_dates(
  dates: &DatesInput,
  graph: &Graph,
  names: &NodeNames,
  log: &dyn LogSink,
) -> Result<NodeMap<DateConstraint>, Report> {
  Ok(read_date_rows(dates)?.pair(graph, names, log))
}

pub(crate) fn read_date_rows(dates: &DatesInput) -> Result<DateRows, Report> {
  let DatesInput {
    metadata,
    date_column,
    date_format,
    allow_invalid_dates,
  } = dates;
  let path = metadata.path.clone();
  let MetadataDates { rows, invalid } = metadata_read_file(
    &path,
    &metadata.delimiters,
    &metadata.id_columns,
    None,
    date_column.as_deref(),
  )
  .and_then(|table| table.dates(&date_parser_options(Some(date_format.as_str()))?))
  .wrap_err("When reading dates")?;
  if !invalid.is_empty() && !allow_invalid_dates {
    let cells = invalid
      .iter()
      .map(|cell| format!("\n  {}", invalid_date_cell(cell)))
      .join("");
    return make_error!(
      "The metadata '{}' has invalid dates:{cells}\nCorrect these cells, or pass --allow-invalid-dates to give these samples no date.",
      path.display()
    );
  }
  Ok(DateRows { path, rows, invalid })
}

pub fn date_parser_options(date_format: Option<&str>) -> Result<DateParserOptions, Report> {
  Ok(DateParserOptions {
    date_format: date_format.map(DateFormat::new).transpose()?,
    ..DateParserOptions::default()
  })
}

#[derive(Debug, Clone)]
pub(crate) struct DatesInput {
  pub(crate) metadata: MetadataInput,
  pub(crate) date_column: Option<String>,
  pub(crate) date_format: String,
  pub(crate) allow_invalid_dates: bool,
}

pub(crate) struct DateRows {
  path: PathBuf,
  rows: Vec<(String, Option<DateConstraint>)>,
  invalid: Vec<InvalidDateCell>,
}

impl DateRows {
  pub(crate) fn pair(self, graph: &Graph, names: &NodeNames, log: &dyn LogSink) -> NodeMap<DateConstraint> {
    let Self { path, rows, invalid } = self;
    if !invalid.is_empty() {
      let cells = invalid.iter().map(invalid_date_cell).collect_vec();
      log.warning(&RunWarning {
        kind: RunWarningKind::InvalidDates,
        message: format!(
          "The metadata '{}' has invalid dates, and these samples get no date: {}",
          path.display(),
          name_list(&cells)
        ),
        names: invalid.iter().map(|cell| cell.name.clone()).sorted().dedup().collect(),
      });
    }
    let pairing = pair_by_name(graph.get_nodes().map(|node| node.key()), names, rows);
    warn_duplicate_names(
      log,
      RunWarningKind::DuplicateMetadataNames,
      &format!("The metadata '{}' has more than one row named", path.display()),
      "TreeTime uses the first row of each name.",
      &pairing.duplicate_entry_names,
    );
    if !pairing.unmatched.is_empty() {
      let shown = pairing
        .unmatched
        .iter()
        .take(UNMATCHED_NAMES_SHOWN)
        .map(|(name, _)| name)
        .join(", ");
      let suffix = if pairing.unmatched.len() > UNMATCHED_NAMES_SHOWN {
        "..."
      } else {
        ""
      };
      progress_warn!(
        log,
        "Date constraints found for {} names not present in tree: {shown}{suffix}",
        pairing.unmatched.len()
      );
    }
    pairing
      .by_node
      .into_iter()
      .filter_map(|(key, date)| Some((key, date?)))
      .collect()
  }
}

fn invalid_date_cell(InvalidDateCell { name, cell, reason }: &InvalidDateCell) -> String {
  format!("{name}: '{cell}' ({reason})")
}
