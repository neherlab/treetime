#[cfg(test)]
mod tests {
  use crate::alphabet::alphabet_config::AlphabetConfig;
  use crate::pretty_assert_ulps_eq;
  use crate::vec_u8;
  use indexmap::indexmap;
  use ndarray::array;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use treetime_primitives::AsciiChar;
  use treetime_utils::error::report_to_string;

  fn config(canonical: &str, ambiguous: &[(u8, &str)], unknown: u8, gap: u8) -> AlphabetConfig {
    AlphabetConfig {
      canonical: canonical.bytes().collect(),
      ambiguous: ambiguous
        .iter()
        .map(|&(key, values)| (key, values.bytes().collect()))
        .collect(),
      unknown,
      gap,
    }
  }

  fn make_valid_config() -> AlphabetConfig {
    AlphabetConfig {
      canonical: vec_u8!['A', 'C', 'G', 'T'],
      ambiguous: indexmap! {
        b'R' => vec_u8!['A', 'G'],
        b'Y' => vec_u8!['C', 'T'],
      },
      unknown: b'N',
      gap: b'-',
    }
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::valid(                       config("ACGT", &[(b'R', "AG"), (b'Y', "CT")], b'N', b'-'), Ok(()))]
  #[case::ambiguous_without_values(    config("ACGT", &[(b'R', "")],                 b'N', b'-'), Ok(()))]
  #[case::gap_equal_to_unknown(        config("ACGT", &[],                           b'-', b'-'), Ok(()))]
  #[case::empty_canonical(             config("",     &[],                           b'N', b'-'), Err("Canonical set of characters is empty. At least one canonical character is required."))]
  #[case::non_char_in_canonical(       config("AC.T", &[],                           b'N', b'-'), Err("Alphabet contains reserved character: ."))]
  #[case::variable_char_in_canonical(  config("AC~T", &[],                           b'N', b'-'), Err("Alphabet contains reserved character: ~"))]
  #[case::fill_char_in_canonical(      config("AC T", &[],                           b'N', b'-'), Err("Alphabet contains reserved character:  "))]
  #[case::reserved_ambiguous_key(      config("ACGT", &[(b'.', "AG")],               b'N', b'-'), Err("Alphabet contains reserved character: ."))]
  #[case::reserved_ambiguous_value(    config("ACGT", &[(b'R', "A.")],               b'N', b'-'), Err("Alphabet contains reserved character: ."))]
  #[case::reserved_unknown(            config("ACGT", &[],                           b'.', b'-'), Err("Alphabet contains reserved character: ."))]
  #[case::reserved_gap(                config("ACGT", &[],                           b'N', b'.'), Err("Alphabet contains reserved character: ."))]
  #[case::duplicate_canonical(         config("ACAT", &[],                           b'N', b'-'), Err("Canonical set contains duplicates: 65"))]
  #[case::canonical_ambiguous_overlap( config("ACGT", &[(b'A', "CG")],               b'N', b'-'), Err("Canonical and ambiguous sets must be disjoint, but these characters are shared: A"))]
  #[case::gap_in_canonical(            config("AC-T", &[],                           b'N', b'-'), Err(r#"Canonical set contains 'gap' character: "-", "A", "C", "T""#))]
  #[case::unknown_in_canonical(        config("ACNT", &[],                           b'N', b'-'), Err(r#"Canonical set contains 'unknown' character: "A", "C", "N", "T""#))]
  #[case::gap_in_ambiguous(            config("ACGT", &[(b'-', "AG")],               b'N', b'-'), Err(r#"Ambiguous set contains 'gap' character: "45""#))]
  #[case::ambiguous_maps_outside(      config("ACGT", &[(b'R', "AX")],               b'N', b'-'), Err(r#"Ambiguous set can only contain mapping(s) to canonical characters, but found: "82" => "X""#))]
  #[trace]
  fn test_alphabet_config_validate(#[case] config: AlphabetConfig, #[case] expected: Result<(), &str>) {
    let actual = config.validate().map_err(|report| report_to_string(&report));
    assert_eq!(expected.map_err(str::to_owned), actual);
  }

  #[test]
  fn test_alphabet_config_create_profile_map() {
    let config = make_valid_config();
    let profile_map = config.create_profile_map().unwrap();

    let profile_a = &profile_map[&AsciiChar::from_byte_unchecked(b'A')];
    let expected_a = array![1.0, 0.0, 0.0, 0.0];
    pretty_assert_ulps_eq!(expected_a, profile_a, max_ulps = 4);

    let profile_r = &profile_map[&AsciiChar::from_byte_unchecked(b'R')];
    let expected_r = array![1.0, 0.0, 1.0, 0.0];
    pretty_assert_ulps_eq!(expected_r, profile_r, max_ulps = 4);

    let profile_n = &profile_map[&AsciiChar::from_byte_unchecked(b'N')];
    let expected_n = array![1.0, 1.0, 1.0, 1.0];
    pretty_assert_ulps_eq!(expected_n, profile_n, max_ulps = 4);
  }

  #[test]
  fn test_alphabet_config_create_profile_map_gap_matches_unknown() {
    let config = make_valid_config();
    let profile_map = config.create_profile_map().unwrap();

    let profile_gap = &profile_map[&AsciiChar::from_byte_unchecked(b'-')];
    let profile_n = &profile_map[&AsciiChar::from_byte_unchecked(b'N')];
    pretty_assert_ulps_eq!(profile_n, profile_gap, max_ulps = 4);
  }

  #[test]
  fn test_alphabet_config_create_profile_map_identity_matrix_for_canonical() {
    let config = AlphabetConfig {
      canonical: vec_u8!['X', 'Y', 'Z'],
      ambiguous: indexmap! {},
      unknown: b'?',
      gap: b'-',
    };
    let profile_map = config.create_profile_map().unwrap();

    let profile_x = &profile_map[&AsciiChar::from_byte_unchecked(b'X')];
    let expected_x = array![1.0, 0.0, 0.0];
    pretty_assert_ulps_eq!(expected_x, profile_x, max_ulps = 4);

    let profile_y = &profile_map[&AsciiChar::from_byte_unchecked(b'Y')];
    let expected_y = array![0.0, 1.0, 0.0];
    pretty_assert_ulps_eq!(expected_y, profile_y, max_ulps = 4);

    let profile_z = &profile_map[&AsciiChar::from_byte_unchecked(b'Z')];
    let expected_z = array![0.0, 0.0, 1.0];
    pretty_assert_ulps_eq!(expected_z, profile_z, max_ulps = 4);
  }

  #[test]
  fn test_alphabet_config_create_profile_map_all_ambiguous() {
    let config = AlphabetConfig {
      canonical: vec_u8!['A', 'C', 'G', 'T'],
      ambiguous: indexmap! {
        b'R' => vec_u8!['A', 'G'],
        b'Y' => vec_u8!['C', 'T'],
        b'S' => vec_u8!['C', 'G'],
        b'W' => vec_u8!['A', 'T'],
      },
      unknown: b'N',
      gap: b'-',
    };
    let profile_map = config.create_profile_map().unwrap();

    let profile_s = &profile_map[&AsciiChar::from_byte_unchecked(b'S')];
    let expected_s = array![0.0, 1.0, 1.0, 0.0];
    pretty_assert_ulps_eq!(expected_s, profile_s, max_ulps = 4);

    let profile_w = &profile_map[&AsciiChar::from_byte_unchecked(b'W')];
    let expected_w = array![1.0, 0.0, 0.0, 1.0];
    pretty_assert_ulps_eq!(expected_w, profile_w, max_ulps = 4);
  }
}
