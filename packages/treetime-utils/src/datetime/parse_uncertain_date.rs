use crate::datetime::date_range::DateRange;
use crate::datetime::datetime::days_in_month;
use crate::datetime::invalid_date::InvalidDate;
use crate::datetime::options::{DateFormat, DateParserOptions};
use eyre::Report;
use itertools::{Itertools, iproduct};
use regex::Captures;
use std::sync::LazyLock;

const SUPPORTED_YEARS: (u32, u32) = (1, 9999);

pub fn parse_date_uncertain(
  date_uncertain_str: &str,
  options: &DateParserOptions,
) -> Result<Option<DateRange>, InvalidDate> {
  options
    .date_format
    .iter()
    .chain(BUILT_IN_UNCERTAIN_DATE_FORMATS.iter())
    .find_map(|format| format.uncertain().captures(date_uncertain_str))
    .map_or(Ok(None), |captures| captured_date_range(&captures))
}

pub(crate) fn parse_date_uncertain_in_format(
  date_uncertain_str: &str,
  format: &DateFormat,
) -> Result<Option<DateRange>, InvalidDate> {
  format
    .uncertain()
    .captures(date_uncertain_str)
    .map_or(Ok(None), |captures| captured_date_range(&captures))
}

fn captured_date_range(captures: &Captures<'_>) -> Result<Option<DateRange>, InvalidDate> {
  let [year, month, day] = ["year", "month", "day"].map(|name| {
    captures
      .name(name)
      .map(|component| component.as_str())
      .filter(|component| !component.chars().all(|c| c == 'X'))
  });
  determine_date_range(year, month, day)
}

fn determine_date_range(
  year: Option<&str>,
  month: Option<&str>,
  day: Option<&str>,
) -> Result<Option<DateRange>, InvalidDate> {
  let Some(year_text) = year else {
    return Ok(None);
  };
  let year = resolve_uncertain_date_component(year_text, SUPPORTED_YEARS).ok_or_else(|| {
    InvalidDate::new(format!(
      "year {year_text} is outside the years {} to {}",
      SUPPORTED_YEARS.0, SUPPORTED_YEARS.1
    ))
  })?;
  let month = month
    .map(|month_text| {
      resolve_uncertain_date_component(month_text, (1, 12))
        .map(|month| (month_text, month))
        .ok_or_else(|| InvalidDate::new(format!("month {month_text} does not exist")))
    })
    .transpose()?;
  let range = match (month, day) {
    (Some((month_text, month)), Some(day_text)) => day_range(year, month, day_text)?
      .ok_or_else(|| InvalidDate::new(format!("day {day_text} does not exist in {year_text}-{month_text}")))?,
    (Some((_, (month_min, month_max))), None) => {
      let day_max = days_in_month(year.1, month_max).map_err(internal)?;
      DateRange::from_ymd((year.0, month_min, 1), (year.1, month_max, day_max)).map_err(internal)?
    },
    (None, _) => DateRange::from_ymd((year.0, 1, 1), (year.1, 12, 31)).map_err(internal)?,
  };
  Ok(Some(range))
}

fn day_range(year: (u32, u32), month: (u32, u32), day: &str) -> Result<Option<DateRange>, InvalidDate> {
  let longest_month = iproduct!(year.0..=year.1, month.0..=month.1)
    .map(|(year, month)| days_in_month(year, month))
    .process_results(|days| days.max())
    .map_err(internal)?
    .unwrap_or(0);
  let Some((day_min, day_max)) = resolve_uncertain_date_component(day, (1, longest_month)) else {
    return Ok(None);
  };
  let last_month_days = days_in_month(year.1, month.1).map_err(internal)?;
  let range = DateRange::from_ymd(
    (year.0, month.0, day_min.min(last_month_days)),
    (year.1, month.1, day_max.min(last_month_days)),
  )
  .map_err(internal)?;
  Ok(Some(range))
}

fn resolve_uncertain_date_component(component: &str, (lower, upper): (u32, u32)) -> Option<(u32, u32)> {
  let min = component_value(component, 0);
  let max = component_value(component, 9);
  (max >= lower && min <= upper).then(|| (min.max(lower), max.min(upper)))
}

fn component_value(component: &str, unknown_digit: u32) -> u32 {
  component
    .chars()
    .fold(0, |value, c| value * 10 + c.to_digit(10).unwrap_or(unknown_digit))
}

#[expect(clippy::needless_pass_by_value, reason = "map_err passes the report by value")]
fn internal(report: Report) -> InvalidDate {
  InvalidDate::new(report.to_string())
}

static BUILT_IN_UNCERTAIN_DATE_FORMATS: LazyLock<Vec<DateFormat>> =
  LazyLock::new(create_built_in_uncertain_date_formats);

#[expect(
  clippy::unwrap_used,
  reason = "the formats are fixed literals, and the uncertain date tests compile every one of them"
)]
fn create_built_in_uncertain_date_formats() -> Vec<DateFormat> {
  #[rustfmt::skip]
  const FORMATS: &[&str] = &[
    "%Y-%m-%d",
    "%Y/%m/%d",
    "%Y.%m.%d",
    "%Y-%m",
    "%Y/%m",
    "%Y.%m",
    "%d-%m-%Y",
    "%d/%m/%Y",
    "%d.%m.%Y",
    "%m-%Y",
    "%m/%Y",
    "%m.%Y",
    "%Y",
    "%Y%m%d",
  ];

  FORMATS
    .iter()
    .map(|&format| DateFormat::new(format).unwrap())
    .collect_vec()
}
