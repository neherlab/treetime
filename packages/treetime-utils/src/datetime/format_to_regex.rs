use maplit::btreemap;
use regex::{Error, Regex};
use std::collections::BTreeMap;
use std::sync::LazyLock;

pub fn date_format_to_regex(format: &str) -> Result<Regex, Error> {
  let escaped_format = regex::escape(format);
  let result = SPEC_MAP.iter().fold(escaped_format, |acc, (spec, expr)| {
    acc.replace(&format!("%{spec}"), expr)
  });
  Regex::new(&format!("^{result}$"))
}

static SPEC_MAP: LazyLock<BTreeMap<char, &'static str>> = LazyLock::new(|| {
  btreemap! {
    'Y' => r"(?P<year>[\dX]{4})",
    'y' => r"(?P<year_short>[\dX]{2})",
    'm' => r"(?P<month>[\dX]{2}|\d)",
    'd' => r"(?P<day>[\dX]{2})",
    'H' => r"(?P<hour>[\dX]{2})",
    'M' => r"(?P<minute>[\dX]{2})",
    'S' => r"(?P<second>[\dX]{2})",
    'w' => r"(?P<week_day>[\dX]{1})",
    'W' => r"(?P<week>[\dX]{2})",
  }
});

#[cfg(test)]
mod tests {
  use super::date_format_to_regex;
  use pretty_assertions::assert_eq;
  use rstest::rstest;

  #[rustfmt::skip]
  #[rstest]
  #[case::ymd_dash(           "2024-07-23", "%Y-%m-%d", "2024-07-23")]
  #[case::ymd_slash(          "2024/07/23", "%Y/%m/%d", "2024-07-23")]
  #[case::ymd_dot(            "2024.07.23", "%Y.%m.%d", "2024-07-23")]
  #[case::dmy_dash(           "23-07-2024", "%d-%m-%Y", "2024-07-23")]
  #[case::dmy_slash(          "23/07/2024", "%d/%m/%Y", "2024-07-23")]
  #[case::dmy_dot(            "23.07.2024", "%d.%m.%Y", "2024-07-23")]
  #[case::compact(            "20240723",   "%Y%m%d",   "2024-07-23")]
  #[case::uncertain_day(      "2024-07-XX", "%Y-%m-%d", "2024-07-XX")]
  #[case::uncertain_month_day("2024-XX-XX", "%Y-%m-%d", "2024-XX-XX")]
  #[trace]
  fn test_date_format_to_regex_captures_year_month_and_day(
    #[case] example: &str,
    #[case] fmt: &str,
    #[case] expected: &str,
  ) {
    let regex = date_format_to_regex(fmt).unwrap();
    let caps = regex.captures(example).unwrap();
    let [year, month, day] = ["year", "month", "day"].map(|name| caps.name(name).map_or("None", |m| m.as_str()));
    assert_eq!(expected, format!("{year}-{month}-{day}"));
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::text_before(    "x2024-07-23", "%Y-%m-%d")]
  #[case::text_after(     "2024-07-23x", "%Y-%m-%d")]
  #[case::compact_as_year("20240723",    "%Y"      )]
  #[case::dot_as_any_char("2024a07a23",  "%Y.%m.%d")]
  #[trace]
  fn test_date_format_to_regex_rejects_text_outside_the_format(#[case] example: &str, #[case] fmt: &str) {
    let regex = date_format_to_regex(fmt).unwrap();
    assert!(!regex.is_match(example));
  }
}
