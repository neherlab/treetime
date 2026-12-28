use crate::csv::{
  ColumnRule, delimiter_from_path, detect_csv_delimiter, find_column, normalize_csv_headers, table_records,
};
use deser::{Deserialize, Serialize};
use eyre::{Report, WrapErr};
use itertools::{Either, Itertools};
use schemars::JsonSchema;
use std::cmp::Ordering;
use std::io::BufRead;
use std::path::Path;
pub use treetime_primitives::date::{DateConstraint, DateExact, DateRange, DateValue};
use treetime_utils::datetime::invalid_date::InvalidDate;
use treetime_utils::datetime::options::DateParserOptions;
use treetime_utils::datetime::parse_date::{parse_date, parse_date_range};
use treetime_utils::datetime::parse_uncertain_date::parse_date_uncertain;
use treetime_utils::datetime::year_fraction::{date_range_to_year_fraction_range, date_to_year_fraction};
use treetime_utils::io::file::read_file_with;
use treetime_utils::{make_internal_report, make_report};

pub fn metadata_read_file(
  filepath: impl AsRef<Path>,
  delimiters: &[char],
  name_candidates: &[String],
  name_column: Option<&str>,
  date_column: Option<&str>,
) -> Result<MetadataTable, Report> {
  let filepath = filepath.as_ref();
  read_file_with(filepath, |reader| {
    metadata_read(
      reader,
      delimiter_from_path(filepath),
      delimiters,
      name_candidates,
      name_column,
      date_column,
    )
  })
}

#[cfg_attr(
  dylint_lib = "custom",
  expect(
    result_defaulted,
    reason = "rows of a table without a date column have no date; the table keeps the error in `date_column`, and reading the dates reports it"
  )
)]
pub fn metadata_read(
  mut reader: impl BufRead,
  path_delimiter: Option<u8>,
  delimiters: &[char],
  name_candidates: &[String],
  name_column: Option<&str>,
  date_column: Option<&str>,
) -> Result<MetadataTable, Report> {
  let id_rule = ColumnRule::requested_or(name_column, ColumnRule::OneOf(name_candidates));
  let date_rule = ColumnRule::requested_or(date_column, ColumnRule::Containing("date"));
  let delimiter = detect_csv_delimiter(&mut reader, path_delimiter, delimiters, |headers| {
    find_column(headers, id_rule).is_ok() && find_column(headers, date_rule).is_ok()
  })
  .or_else(|_without_dates| {
    detect_csv_delimiter(&mut reader, path_delimiter, delimiters, |headers| {
      find_column(headers, id_rule).is_ok()
    })
  })
  .wrap_err("When detecting the metadata delimiter")?;

  let mut reader = table_records(reader, delimiter);
  let written = reader.read::<Vec<String>>()?.unwrap_or_default();
  let columns = normalize_csv_headers(&written);
  let id_index = find_column(&written, id_rule)?;
  let date_index = find_column(&written, date_rule);

  let rows = reader
    .iter::<Vec<String>>()
    .enumerate()
    .map(|(index, record)| {
      let record = record?;
      let name = record
        .get(id_index)
        .ok_or_else(|| make_internal_report!("Row '{index}': Unable to get column with index '{id_index}'"))?
        .clone();
      let date = date_index
        .as_ref()
        .ok()
        .map(|&date_index| {
          record
            .get(date_index)
            .cloned()
            .ok_or_else(|| make_internal_report!("Row '{index}': Unable to get column with index '{date_index}'"))
        })
        .transpose()?;
      Ok(MetadataRow { name, date })
    })
    .collect::<Result<Vec<_>, Report>>()?;

  Ok(MetadataTable {
    delimiter: char::from(delimiter),
    id_column: columns[id_index].clone(),
    date_column: date_index.map(|index| columns[index].clone()),
    columns,
    rows,
  })
}

#[derive(Debug)]
pub struct MetadataTable {
  pub delimiter: char,
  pub columns: Vec<String>,
  pub id_column: String,
  pub date_column: Result<String, Report>,
  pub rows: Vec<MetadataRow>,
}

impl MetadataTable {
  pub fn dates(&self, options: &DateParserOptions) -> Result<MetadataDates, Report> {
    let column = self.date_column.as_ref().map_err(|report| make_report!("{report}"))?;
    let cells = self
      .rows
      .iter()
      .enumerate()
      .map(|(index, row)| {
        let raw = row
          .date
          .as_deref()
          .ok_or_else(|| make_internal_report!("Row '{index}' has no value in date column '{column}'"))?;
        Ok((row.name.clone(), raw))
      })
      .collect::<Result<Vec<_>, Report>>()?;
    let (rows, invalid) = cells
      .into_iter()
      .partition_map(|(name, raw)| match read_date(raw, options) {
        Ok(date) => Either::Left((name, date)),
        Err(InvalidDate { reason }) => Either::Right(InvalidDateCell {
          name,
          cell: raw.trim().to_owned(),
          reason,
        }),
      });
    Ok(MetadataDates { rows, invalid })
  }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MetadataRow {
  pub name: String,
  pub date: Option<String>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct MetadataDates {
  pub rows: Vec<(String, Option<DateConstraint>)>,
  pub invalid: Vec<InvalidDateCell>,
}

/// A cell of the date column that is written as a date but holds no possible date, such as `2021-02-29`.
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
pub struct InvalidDateCell {
  /// Sample name of the row.
  pub name: String,
  /// The cell, as written.
  pub cell: String,
  /// Why the cell holds no possible date.
  pub reason: String,
}

pub(crate) fn read_date(date_str: &str, options: &DateParserOptions) -> Result<Option<DateConstraint>, InvalidDate> {
  let trimmed = date_str.trim();
  let value = read_date_value(trimmed, options)?;
  Ok(value.map(|value| DateConstraint {
    raw: trimmed.to_owned(),
    value,
  }))
}

#[cfg_attr(
  dylint_lib = "custom",
  expect(
    error_dropped_by_pattern,
    reason = "each date notation is tried in turn; a cell that is no calendar date or no number can belong to a later notation"
  )
)]
fn read_date_value(cell: &str, options: &DateParserOptions) -> Result<Option<DateValue>, InvalidDate> {
  if let Ok(numeric_date) = cell.parse::<f64>()
    && numeric_date.is_finite()
    && (1000.0..=3000.0).contains(&numeric_date)
  {
    return Ok(Some(DateValue::Exact(DateExact { value: numeric_date })));
  }

  if let Ok(date) = parse_date(cell, options) {
    return Ok(Some(DateValue::Exact(DateExact {
      value: date_to_year_fraction(&date),
    })));
  }

  if let Ok(numeric_date) = cell.parse::<f64>()
    && numeric_date.is_finite()
  {
    return Ok(Some(DateValue::Exact(DateExact { value: numeric_date })));
  }

  if let Some(date_range) = parse_date_uncertain(cell, options)? {
    let (start, end) = date_range_to_year_fraction_range(&date_range);
    return Ok(Some(DateValue::Uncertain(DateRange { start, end })));
  }

  if let Some(date_range) = parse_date_range(cell, options)? {
    let (start, end) = date_range_to_year_fraction_range(&date_range);
    return date_between(start, end, DateValue::Range).map(Some);
  }

  numeric_date_range(cell)
}

fn numeric_date_range(cell: &str) -> Result<Option<DateValue>, InvalidDate> {
  let Some(bounds) = cell.strip_prefix('[').and_then(|rest| rest.strip_suffix(']')) else {
    return Ok(None);
  };
  let Some((start, end)) = bounds.split_once(':') else {
    return Err(InvalidDate::new(
      "a numeric date range needs two bounds, such as [2013.2:2013.7]",
    ));
  };
  let (start, end) = (numeric_range_bound(start)?, numeric_range_bound(end)?);
  date_between(start, end, DateValue::Uncertain).map(Some)
}

fn numeric_range_bound(bound: &str) -> Result<f64, InvalidDate> {
  let bound = bound.trim();
  if bound.is_empty() {
    return Err(InvalidDate::new("a bound of the range is missing"));
  }
  match bound.parse::<f64>() {
    Ok(value) if value.is_finite() => Ok(value),
    Ok(_) => Err(InvalidDate::new(format!("bound {bound} is not a finite number"))),
    Err(error) => Err(InvalidDate::new(format!("bound {bound} is not a number ({error})"))),
  }
}

fn date_between(start: f64, end: f64, range: fn(DateRange) -> DateValue) -> Result<DateValue, InvalidDate> {
  match start.total_cmp(&end) {
    Ordering::Less => Ok(range(DateRange { start, end })),
    Ordering::Equal => Ok(DateValue::Exact(DateExact { value: start })),
    Ordering::Greater => Err(InvalidDate::new("the range ends before it begins")),
  }
}
