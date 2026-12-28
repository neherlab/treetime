use crate::datetime::format_to_regex::date_format_to_regex;
use chrono::{NaiveDate, NaiveTime};
use eyre::{Report, WrapErr};
use getset::Getters;
use regex::Regex;
use smart_default::SmartDefault;

#[derive(Debug, Default, Clone)]
pub struct DateParserOptions {
  pub date_format: Option<DateFormat>,
  pub default_time_of_day: TimeOfDay,
}

#[derive(Debug, Clone, Getters)]
#[getset(get = "pub(crate)")]
pub struct DateFormat {
  format: String,
  uncertain: Regex,
}

impl DateFormat {
  pub fn new(format: impl Into<String>) -> Result<Self, Report> {
    let format = format.into();
    let uncertain =
      date_format_to_regex(&format).wrap_err_with(|| format!("When reading the date format '{format}'"))?;
    Ok(Self { format, uncertain })
  }
}

#[derive(Debug, SmartDefault, Clone, Copy)]
pub enum TimeOfDay {
  Dawn,

  #[default]
  Noon,

  Dusk,

  Custom(NaiveTime),

  CustomFn(fn(&NaiveDate) -> NaiveTime),
}
