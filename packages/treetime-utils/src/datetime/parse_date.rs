use crate::datetime::date_range::DateRange;
use crate::datetime::datetime::{LAST_NANOSECOND, NOON};
use crate::datetime::invalid_date::InvalidDate;
use crate::datetime::options::{DateFormat, DateParserOptions, TimeOfDay};
use crate::datetime::parse_uncertain_date::parse_date_uncertain_in_format;
use crate::make_error;
use chrono::{DateTime, NaiveDate, NaiveTime, TimeZone, Utc};
use eyre::{Report, WrapErr};
use itertools::{Itertools, iproduct};
use regex::Regex;
use std::sync::LazyLock;

pub fn parse_date(date_str: impl AsRef<str>, options: &DateParserOptions) -> Result<DateTime<Utc>, Report> {
  let date_str = date_str.as_ref();
  let built_in_formats = BUILT_IN_DATE_FORMATS
    .iter()
    .filter(|built_in| built_in.shape.as_ref().is_none_or(|shape| shape.is_match(date_str)))
    .map(|built_in| built_in.format);
  let formats = options
    .date_format
    .iter()
    .map(|format| format.format().as_str())
    .chain(built_in_formats);
  parse_date_with_formats(date_str, formats, options)
}

#[cfg_attr(
  dylint_lib = "custom",
  expect(
    error_dropped_by_pattern,
    reason = "each accepted format is tried in turn; the final error names the unrecognized input"
  )
)]
pub fn parse_date_with_formats(
  date_str: impl AsRef<str>,
  date_formats: impl IntoIterator<Item = impl AsRef<str>>,
  options: &DateParserOptions,
) -> Result<DateTime<Utc>, Report> {
  let date_str = date_str.as_ref();
  for format in date_formats {
    let format = format.as_ref();
    if let Ok(datetime) = parse_date_with_format(date_str, format, options) {
      return Ok(datetime);
    }
  }
  make_error!("Unrecognized date format: {date_str}")
}

pub fn parse_date_range(date_range_str: &str, options: &DateParserOptions) -> Result<Option<DateRange>, InvalidDate> {
  let Some(DateRangeParts {
    shape,
    begin,
    between,
    end,
  }) = DATE_RANGE_SHAPES.iter().find_map(|shape| shape.parts(date_range_str))
  else {
    return Ok(None);
  };
  shape.check_separator(between.trim())?;
  let [begin, end] = [begin, end].map(|date| shape.read_bound(date, options));
  Ok(Some(DateRange::new(begin?, end?)))
}

pub fn parse_date_with_format(
  date_str: impl AsRef<str>,
  format: impl AsRef<str>,
  options: &DateParserOptions,
) -> Result<DateTime<Utc>, Report> {
  let date_str = date_str.as_ref();
  let format = format.as_ref();
  let naive_date = NaiveDate::parse_from_str(date_str, format)
    .wrap_err_with(|| format!("When parsing date '{date_str}' using format '{format}'"))?;
  let time = match options.default_time_of_day {
    TimeOfDay::Dawn => NaiveTime::MIN,
    TimeOfDay::Noon => NOON,
    TimeOfDay::Dusk => LAST_NANOSECOND,
    TimeOfDay::Custom(time) => time,
    TimeOfDay::CustomFn(func) => func(&naive_date),
  };
  Ok(Utc.from_utc_datetime(&naive_date.and_time(time)))
}

static BUILT_IN_DATE_FORMATS: LazyLock<Vec<BuiltInDateFormat>> = LazyLock::new(create_built_in_date_formats);

#[expect(
  clippy::unwrap_used,
  reason = "the shapes are fixed literals, and the date reading tests compile every one of them"
)]
fn create_built_in_date_formats() -> Vec<BuiltInDateFormat> {
  #[rustfmt::skip]
  const FORMATS: &[(&str, Option<&str>)] = &[
    ( "%Y-%m-%d",   None             ),
    ( "%Y/%m/%d",   None             ),
    ( "%Y.%m.%d",   None             ),
    ( "%d-%m-%Y",   None             ),
    ( "%d/%m/%Y",   None             ),
    ( "%d.%m.%Y",   None             ),
    ( "%Y%m%d",     None             ),
    ( "%Y-%j",      Some(r"-\d{3}$") ),
    ( "%Y-W%W-%w",  None             ),
    ( "%m/%d/%Y",   None             ),
    ( "%B %d, %Y",  None             ),
  ];

  FORMATS
    .iter()
    .map(|&(format, shape)| BuiltInDateFormat {
      format,
      shape: shape.map(|shape| Regex::new(shape).unwrap()),
    })
    .collect_vec()
}

struct BuiltInDateFormat {
  format: &'static str,
  shape: Option<Regex>,
}

static DATE_RANGE_SHAPES: LazyLock<Vec<DateRangeShape>> = LazyLock::new(create_date_range_shapes);

#[expect(
  clippy::unwrap_used,
  reason = "the patterns and formats are fixed literals, and the date range tests compile every one of them"
)]
fn create_date_range_shapes() -> Vec<DateRangeShape> {
  #[rustfmt::skip]
  const DATE_PATTERNS: &[(&str, &str)] = &[
    ( r"\d{4}-\d{2}-\d{2}",     "%Y-%m-%d" ),
    ( r"\d{4}\d{2}\d{2}",       "%Y%m%d"   ),
    ( r"\d{2}\.\d{2}\.\d{4}",   "%d.%m.%Y" ),
    ( r"\d{4}-W\d{2}-7",        "%Y-W%W-7" ),
  ];
  const PLAIN_SEPARATORS: &[&str] = &["/", "..", "...", "-", ",", ";", ":", "to"];
  const BRACKETED_SEPARATORS: &[&str] = &["..", "...", ",", ";", ":", "to"];
  #[rustfmt::skip]
  const NOTATIONS: &[(&str, &str, &[&str])] = &[
    ( "",    "",    PLAIN_SEPARATORS     ),
    ( r"\[", r"\]", BRACKETED_SEPARATORS ),
    ( r"\(", r"\)", BRACKETED_SEPARATORS ),
    ( r"\{", r"\}", BRACKETED_SEPARATORS ),
  ];

  iproduct!(DATE_PATTERNS, NOTATIONS)
    .map(|(&(date, format), &(open, close, separators))| DateRangeShape {
      regex: Regex::new(&format!(
        r"^{open}\s*(?P<begin>{date})\s*{close}(?P<between>(?s:.*)){open}\s*(?P<end>{date})\s*{close}$"
      ))
      .unwrap(),
      format: DateFormat::new(format).unwrap(),
      separators,
    })
    .collect_vec()
}

struct DateRangeShape {
  regex: Regex,
  format: DateFormat,
  separators: &'static [&'static str],
}

impl DateRangeShape {
  fn parts<'a>(&'a self, date_range_str: &'a str) -> Option<DateRangeParts<'a>> {
    let captures = self.regex.captures(date_range_str)?;
    Some(DateRangeParts {
      shape: self,
      begin: captures.name("begin")?.as_str(),
      between: captures.name("between")?.as_str(),
      end: captures.name("end")?.as_str(),
    })
  }

  fn check_separator(&self, between: &str) -> Result<(), InvalidDate> {
    if self.separators.contains(&between) {
      return Ok(());
    }
    let problem = if between.is_empty() {
      "no range separator between the dates".to_owned()
    } else {
      format!("'{between}' between the dates is no range separator")
    };
    Err(InvalidDate::new(format!(
      "{problem}; use one of {}",
      self.separators.join(" ")
    )))
  }

  fn read_bound(&self, date: &str, options: &DateParserOptions) -> Result<DateTime<Utc>, InvalidDate> {
    parse_date_with_format(date, self.format.format(), options).map_err(|report| {
      parse_date_uncertain_in_format(date, &self.format)
        .err()
        .unwrap_or_else(|| InvalidDate::new(format!("{date} is not a calendar date ({})", report.root_cause())))
    })
  }
}

struct DateRangeParts<'a> {
  shape: &'a DateRangeShape,
  begin: &'a str,
  between: &'a str,
  end: &'a str,
}
