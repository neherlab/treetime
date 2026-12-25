#[cfg(test)]
mod tests {
  use crate::fmt::string::{TruncateDirection, truncate};
  use pretty_assertions::assert_eq;
  use rstest::rstest;

  #[rustfmt::skip]
  #[rstest]
  #[case::fits_in_chars(    ("ÄÖÜäöüß",    7, "...", TruncateDirection::Right),  "ÄÖÜäöüß")]
  #[case::right_multibyte(  ("Zürich/ÄÖÜ", 6, "...", TruncateDirection::Right),  "Zür...")]
  #[case::left_multibyte(   ("Zürich/ÄÖÜ", 5, "ø",   TruncateDirection::Left),   "ø/ÄÖÜ")]
  #[case::middle_multibyte( ("ÄÖÜäöüß",    4, "",    TruncateDirection::Middle), "ÄÖüß")]
  #[trace]
  fn test_truncate_cuts_multibyte_text_at_character_boundaries(
    #[case] (input, max_len, ellipsis, direction): (&str, usize, &str, TruncateDirection),
    #[case] expected: &str,
  ) {
    let actual = truncate(input, max_len, Some(ellipsis), direction);
    assert_eq!(expected, actual);
  }
}
