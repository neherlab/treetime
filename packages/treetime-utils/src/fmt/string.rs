use itertools::Itertools;
use std::fmt::Display;

const NAMES_SHOWN: usize = 3;

#[macro_export]
macro_rules! o {
  ($x:expr $(,)?) => {
    ToOwned::to_owned($x)
  };
}

pub fn quote(x: impl Display) -> String {
  format!("\"{x}\"")
}

pub fn quote_single(x: impl Display) -> String {
  format!("'{x}'")
}

pub fn name_list(names: &[String]) -> String {
  let shown = names.iter().take(NAMES_SHOWN).join(", ");
  if names.len() > NAMES_SHOWN {
    format!("{shown}, and {} more", names.len() - NAMES_SHOWN)
  } else {
    shown
  }
}

pub fn counted(count: usize, noun: &str) -> String {
  if count == 1 {
    format!("{count} {noun}")
  } else {
    format!("{count} {noun}s")
  }
}

pub fn truncate_right_with_ellipsis(s: impl AsRef<str>, max_len: usize) -> String {
  truncate(s, max_len, Some("..."), TruncateDirection::Right)
}

#[expect(
  clippy::integer_division,
  reason = "intentional halving of the budget for middle truncation; the remainder is assigned to the right half"
)]
pub fn truncate(s: impl AsRef<str>, max_len: usize, ellipsis: Option<&str>, direction: TruncateDirection) -> String {
  let s = s.as_ref();
  let len = s.chars().count();
  if len <= max_len {
    return s.into();
  }

  let ellipsis = ellipsis.filter(|ell| ell.chars().count() <= max_len).unwrap_or("");
  let kept = max_len - ellipsis.chars().count();
  let (head, tail) = match direction {
    TruncateDirection::Right => (kept, 0),
    TruncateDirection::Left => (0, kept),
    TruncateDirection::Middle => (kept / 2, kept - kept / 2),
  };
  s.chars()
    .take(head)
    .chain(ellipsis.chars())
    .chain(s.chars().skip(len - tail))
    .collect()
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TruncateDirection {
  Left,
  Right,
  Middle,
}
