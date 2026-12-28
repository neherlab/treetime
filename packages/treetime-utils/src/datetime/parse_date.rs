use crate::datetime::date_range::DateRange;
use crate::datetime::datetime::{LAST_NANOSECOND, NOON};
use crate::datetime::invalid_date::InvalidDate;
use crate::datetime::options::{DateParserOptions, TimeOfDay};
use crate::datetime::parse_uncertain_date::parse_date_uncertain;
use crate::make_error;
use chrono::{DateTime, NaiveDate, NaiveTime, TimeZone, Utc};
use eyre::{Report, WrapErr};
use itertools::Itertools;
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
  let Some((begin, end, format)) = DATE_RANGE_REGEX.iter().find_map(|(regex, format)| {
    let captures = regex.captures(date_range_str)?;
    Some((captures.name("begin")?.as_str(), captures.name("end")?.as_str(), format))
  }) else {
    return Ok(None);
  };
  let [begin, end] = [begin, end].map(|date| {
    parse_date_with_format(date, format, options).map_err(|report| {
      parse_date_uncertain(date, options)
        .err()
        .unwrap_or_else(|| InvalidDate::new(format!("{date} is not a calendar date ({})", report.root_cause())))
    })
  });
  let (begin, end) = (begin?, end?);
  if end < begin {
    return Err(InvalidDate::new("the range ends before it begins"));
  }
  Ok(Some(DateRange::new(begin, end)))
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

static DATE_RANGE_REGEX: LazyLock<Vec<(Regex, String)>> = LazyLock::new(create_date_range_regexes);

#[expect(
  clippy::unwrap_used,
  reason = "the patterns combine fixed date and separator literals, and the date parsing tests compile every one of them"
)]
fn create_date_range_regexes() -> Vec<(Regex, String)> {
  #[rustfmt::skip]
  const DATE_PATTERNS: &[(&str, &str)] = &[
    ( r"\d{4}-\d{2}-\d{2}",     "%Y-%m-%d" ),
    ( r"\d{4}\d{2}\d{2}",       "%Y%m%d"   ),
    ( r"\d{2}\.\d{2}\.\d{4}",   "%d.%m.%Y" ),
    ( r"\d{4}-W\d{2}-7",        "%Y-W%W-7" ),
  ];

  let mut regexes = vec![];

  {
    const SEPARATORS: &[&str] = &["/", "..", "...", "-", ",", ";", ":"];
    for pattern in DATE_PATTERNS {
      for separator in SEPARATORS {
        let format = pattern.0;
        let regex = Regex::new(&format!(r"^(?P<begin>{format})\s*{separator}\s*(?P<end>{format})$")).unwrap();
        regexes.push((regex, pattern.1.to_owned()));
      }
    }
  }

  {
    const PARENS: &[(&str, &str)] = &[(r"\[", r"\]"), (r"\(", r"\)"), (r"\{", r"\}")];
    const SEPARATORS: &[&str] = &["..", "...", ",", ";", ":"];
    for pattern in DATE_PATTERNS {
      for (left_paren, right_paren) in PARENS {
        for separator in SEPARATORS {
          let format = pattern.0;
          let regex = Regex::new(&format!(
            r"^{left_paren}\s*(?P<begin>{format})\s*{right_paren}\s*{separator}\s*{left_paren}\s*(?P<end>{format})\s*{right_paren}$"
          ))
          .unwrap();
          regexes.push((regex, pattern.1.to_owned()));
        }
      }
    }
  }

  regexes
}
