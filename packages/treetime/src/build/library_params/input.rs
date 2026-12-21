use crate::build::params::{InvalidBuildParam, check_above, check_max, check_min};
use crate::o;
use itertools::Itertools;
use std::cmp::Ordering;
use std::fmt;

pub const LIBRARY_COUNT_MAX: usize = 0x7FFF_FFFF;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LibraryInput {
  pub model: String,
  pub options: Vec<String>,
  pub outgroup: Option<LibraryOutgroup>,
}

pub(crate) fn check_count(field: &'static str, value: usize, min: usize) -> Result<(), InvalidBuildParam> {
  check_range(field, value, min, LIBRARY_COUNT_MAX)
}

pub(crate) fn check_range<T: PartialOrd + fmt::Display + Copy>(
  field: &'static str,
  value: T,
  min: T,
  max: T,
) -> Result<(), InvalidBuildParam> {
  check_min(field, value, min)?;
  check_max(field, value, max)
}

pub(crate) fn check_below<T: PartialOrd + fmt::Display + Copy>(
  field: &'static str,
  value: T,
  max: T,
) -> Result<(), InvalidBuildParam> {
  if matches!(value.partial_cmp(&max), Some(Ordering::Less)) {
    Ok(())
  } else {
    Err(InvalidBuildParam {
      field,
      value: value.to_string(),
      bound: format!("less than {max}"),
    })
  }
}

pub(crate) fn check_values_above(field: &'static str, values: &[f64], min: f64) -> Result<(), InvalidBuildParam> {
  values.iter().try_for_each(|&value| {
    check_finite(field, value)?;
    check_above(field, value, min)
  })
}

pub(crate) fn check_unique_names(field: &'static str, names: &[String]) -> Result<(), InvalidBuildParam> {
  match names.iter().duplicates().next() {
    Some(name) => Err(InvalidBuildParam {
      field,
      value: format!("'{name}'"),
      bound: o!("a list of distinct sample names"),
    }),
    None => Ok(()),
  }
}

pub(crate) fn outgroup(flag: &'static str, samples: &[String]) -> Option<LibraryOutgroup> {
  (!samples.is_empty()).then(|| LibraryOutgroup {
    flag,
    samples: samples.to_vec(),
  })
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LibraryOutgroup {
  pub flag: &'static str,
  pub samples: Vec<String>,
}

pub(crate) fn check_finite(field: &'static str, value: f64) -> Result<(), InvalidBuildParam> {
  if value.is_finite() {
    Ok(())
  } else {
    Err(InvalidBuildParam {
      field,
      value: value.to_string(),
      bound: o!("a finite number"),
    })
  }
}

pub(crate) fn format_reals(values: &[f64]) -> String {
  values.iter().map(|&value| format_real(value)).join("/")
}

pub(crate) fn format_real(value: f64) -> String {
  let value = if value == 0.0 { 0.0 } else { value };
  let plain = value.to_string();
  let scientific = format!("{value:e}");
  if scientific.len() < plain.len() {
    scientific
  } else {
    plain
  }
}

pub(crate) fn flag(name: &'static str, value: Option<impl ToString>) -> Vec<String> {
  value.map_or_else(Vec::new, |value| vec![o!(name), value.to_string()])
}
