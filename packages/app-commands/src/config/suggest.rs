use itertools::Itertools;
use treetime::partition::rule_labels::nearest_label;

pub fn suggestion_suffix(input: &str, candidates: &[&str]) -> String {
  match nearest_label(input, candidates) {
    Some(best) => format!("did you mean `{best}`? Valid values: {}", valid_values(candidates)),
    None => format!("valid values: {}", valid_values(candidates)),
  }
}

pub fn valid_values(candidates: &[&str]) -> String {
  candidates
    .iter()
    .sorted()
    .map(|candidate| format!("`{candidate}`"))
    .join(", ")
}

#[cfg(test)]
mod tests {
  use super::*;
  use pretty_assertions::assert_eq;

  #[test]
  fn test_suggest_valid_values_sorted_and_quoted() {
    assert_eq!(
      "`ancestral`, `clock`, `timetree`",
      valid_values(&["timetree", "ancestral", "clock"])
    );
  }
}
