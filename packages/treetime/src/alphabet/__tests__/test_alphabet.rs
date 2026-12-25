#[cfg(test)]
mod tests {
  use crate::alphabet::alphabet::{Alphabet, AlphabetName};
  use crate::alphabet::alphabet_config::AlphabetConfig;
  use crate::pretty_assert_ulps_eq;
  use crate::vec_u8;
  use indexmap::indexmap;
  use itertools::Itertools;
  use ndarray::array;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use treetime_primitives::{AlphabetLike, AsciiChar};

  #[rustfmt::skip]
  #[rstest]
  #[case::nuc(AlphabetName::Nuc, "ACGT",                  b'N', b'-')]
  #[case::aa( AlphabetName::Aa,  "ACDEFGHIKLMNPQRSTVWY*", b'X', b'-')]
  #[trace]
  fn test_alphabet_builtin_canonical_unknown_and_gap(
    #[case] name: AlphabetName,
    #[case] canonical: &str,
    #[case] unknown: u8,
    #[case] gap: u8,
  ) {
    let alphabet = Alphabet::new(name).unwrap();

    let expected = (canonical.bytes().map(AsciiChar::from_byte_unchecked).collect_vec(), unknown, gap);
    let actual = (alphabet.canonical().collect_vec(), u8::from(alphabet.unknown()), u8::from(alphabet.gap()));
    assert_eq!(expected, actual);
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::canonical(b'A', (true,  false, true,  false, false, true))]
  #[case::ambiguous(b'R', (false, true,  true,  false, false, true))]
  #[case::unknown(  b'N', (false, false, false, true,  false, true))]
  #[case::gap(      b'-', (false, false, false, false, true,  true))]
  #[case::foreign(  b'X', (false, false, false, false, false, false))]
  #[trace]
  fn test_alphabet_nuc_classifies_each_character(
    #[case] c: u8,
    #[case] expected: (bool, bool, bool, bool, bool, bool),
  ) {
    let alphabet = Alphabet::new(AlphabetName::Nuc).unwrap();
    let c = AsciiChar::from_byte_unchecked(c);

    let actual = (
      alphabet.is_canonical(c),
      alphabet.is_ambiguous(c),
      alphabet.is_determined(c),
      alphabet.is_unknown(c),
      alphabet.is_gap(c),
      alphabet.contains(c),
    );
    assert_eq!(expected, actual);
  }

  #[test]
  fn test_alphabet_nuc_get_profile_canonical() {
    let alphabet = Alphabet::new(AlphabetName::Nuc).unwrap();

    let profile_a = alphabet.get_profile(AsciiChar::from_byte_unchecked(b'A')).unwrap();
    let expected_a = array![1.0, 0.0, 0.0, 0.0];
    pretty_assert_ulps_eq!(expected_a, profile_a, max_ulps = 4);

    let profile_c = alphabet.get_profile(AsciiChar::from_byte_unchecked(b'C')).unwrap();
    let expected_c = array![0.0, 1.0, 0.0, 0.0];
    pretty_assert_ulps_eq!(expected_c, profile_c, max_ulps = 4);

    let profile_g = alphabet.get_profile(AsciiChar::from_byte_unchecked(b'G')).unwrap();
    let expected_g = array![0.0, 0.0, 1.0, 0.0];
    pretty_assert_ulps_eq!(expected_g, profile_g, max_ulps = 4);

    let profile_t = alphabet.get_profile(AsciiChar::from_byte_unchecked(b'T')).unwrap();
    let expected_t = array![0.0, 0.0, 0.0, 1.0];
    pretty_assert_ulps_eq!(expected_t, profile_t, max_ulps = 4);
  }

  #[test]
  fn test_alphabet_nuc_get_profile_ambiguous() {
    let alphabet = Alphabet::new(AlphabetName::Nuc).unwrap();

    let profile_r = alphabet.get_profile(AsciiChar::from_byte_unchecked(b'R')).unwrap();
    let expected_r = array![1.0, 0.0, 1.0, 0.0];
    pretty_assert_ulps_eq!(expected_r, profile_r, max_ulps = 4);

    let profile_y = alphabet.get_profile(AsciiChar::from_byte_unchecked(b'Y')).unwrap();
    let expected_y = array![0.0, 1.0, 0.0, 1.0];
    pretty_assert_ulps_eq!(expected_y, profile_y, max_ulps = 4);
  }

  #[test]
  fn test_alphabet_nuc_get_profile_unknown() {
    let alphabet = Alphabet::new(AlphabetName::Nuc).unwrap();
    let profile_n = alphabet.get_profile(AsciiChar::from_byte_unchecked(b'N')).unwrap();
    let expected_n = array![1.0, 1.0, 1.0, 1.0];
    pretty_assert_ulps_eq!(expected_n, profile_n, max_ulps = 4);
  }

  #[test]
  fn test_alphabet_nuc_char_to_set_canonical() {
    let alphabet = Alphabet::new(AlphabetName::Nuc).unwrap();
    let set = alphabet.char_to_set(AsciiChar::from_byte_unchecked(b'A'));
    let expected_len = 1;
    assert_eq!(expected_len, set.len());
    assert!(set.contains(AsciiChar::from_byte_unchecked(b'A')));
  }

  #[test]
  fn test_alphabet_nuc_set_to_char() {
    let alphabet = Alphabet::new(AlphabetName::Nuc).unwrap();
    let set = alphabet.char_to_set(AsciiChar::from_byte_unchecked(b'R'));
    let actual = alphabet.set_to_char(set);
    let expected = AsciiChar::from_byte_unchecked(b'R');
    assert_eq!(expected, actual);
  }

  #[test]
  fn test_alphabet_nuc_construct_profile() {
    let alphabet = Alphabet::new(AlphabetName::Nuc).unwrap();
    let actual = alphabet
      .construct_profile([
        AsciiChar::from_byte_unchecked(b'A'),
        AsciiChar::from_byte_unchecked(b'G'),
      ])
      .unwrap();
    let expected = array![1.0, 0.0, 1.0, 0.0];
    pretty_assert_ulps_eq!(expected, actual, max_ulps = 4);
  }

  #[test]
  fn test_alphabet_gap_profile_matches_unknown() {
    let alphabet = Alphabet::new(AlphabetName::Nuc).unwrap();
    let profile_gap = alphabet.get_profile(AsciiChar::from_byte_unchecked(b'-')).unwrap();
    let profile_unknown = alphabet.get_profile(AsciiChar::from_byte_unchecked(b'N')).unwrap();
    pretty_assert_ulps_eq!(profile_unknown, profile_gap, max_ulps = 4);
  }

  #[test]
  fn test_alphabet_nuc_chars_iterator() {
    let alphabet = Alphabet::new(AlphabetName::Nuc).unwrap();
    let chars = alphabet.chars().collect_vec();
    let expected_len = 16;
    assert_eq!(expected_len, chars.len());
    assert!(chars.contains(&AsciiChar::from_byte_unchecked(b'A')));
    assert!(chars.contains(&AsciiChar::from_byte_unchecked(b'C')));
    assert!(chars.contains(&AsciiChar::from_byte_unchecked(b'G')));
    assert!(chars.contains(&AsciiChar::from_byte_unchecked(b'T')));
    assert!(chars.contains(&AsciiChar::from_byte_unchecked(b'N')));
    assert!(chars.contains(&AsciiChar::from_byte_unchecked(b'-')));
    assert!(chars.contains(&AsciiChar::from_byte_unchecked(b'R')));
  }

  #[test]
  fn test_alphabet_nuc_determined_iterator() {
    let alphabet = Alphabet::new(AlphabetName::Nuc).unwrap();
    let determined = alphabet.determined().collect_vec();
    let expected_len = 14;
    assert_eq!(expected_len, determined.len());
    assert!(determined.contains(&AsciiChar::from_byte_unchecked(b'A')));
    assert!(determined.contains(&AsciiChar::from_byte_unchecked(b'R')));
    assert!(!determined.contains(&AsciiChar::from_byte_unchecked(b'N')));
    assert!(!determined.contains(&AsciiChar::from_byte_unchecked(b'-')));
  }

  #[test]
  fn test_alphabet_construct_profile_empty() {
    let alphabet = Alphabet::new(AlphabetName::Nuc).unwrap();
    let actual = alphabet.construct_profile::<[AsciiChar; 0], _>([]).unwrap();
    let expected = array![0.0, 0.0, 0.0, 0.0];
    pretty_assert_ulps_eq!(expected, actual, max_ulps = 4);
  }

  #[test]
  fn test_alphabet_seq2prof_with_ambiguous() {
    let alphabet = Alphabet::new(AlphabetName::Nuc).unwrap();
    let seq = [
      AsciiChar::from_byte_unchecked(b'R'),
      AsciiChar::from_byte_unchecked(b'Y'),
    ];
    let actual = alphabet.seq2prof(&seq).unwrap();
    let expected_shape = [2, 4];
    assert_eq!(expected_shape, actual.shape());

    let expected_row0 = array![1.0, 0.0, 1.0, 0.0];
    pretty_assert_ulps_eq!(expected_row0, actual.row(0).to_owned(), max_ulps = 4);

    let expected_row1 = array![0.0, 1.0, 0.0, 1.0];
    pretty_assert_ulps_eq!(expected_row1, actual.row(1).to_owned(), max_ulps = 4);
  }

  #[rstest]
  #[case::nuc(AlphabetName::Nuc, "nuc")]
  #[case::aa(AlphabetName::Aa, "aa")]
  #[trace]
  fn test_alphabet_name_display(#[case] name: AlphabetName, #[case] expected: &str) {
    let actual = name.to_string();
    assert_eq!(expected, actual);
  }

  #[test]
  fn test_alphabet_with_custom_config() {
    let config = AlphabetConfig {
      canonical: vec_u8!['X', 'Y', 'Z'],
      ambiguous: indexmap! {
        b'W' => vec_u8!['X', 'Y'],
      },
      unknown: b'?',
      gap: b'-',
    };
    let alphabet = Alphabet::with_config(AlphabetName::Nuc, &config).unwrap();

    let expected_n_canonical = 3;
    assert_eq!(expected_n_canonical, alphabet.n_canonical());

    assert!(alphabet.is_ambiguous(AsciiChar::from_byte_unchecked(b'W')));

    let expected_unknown = AsciiChar::from_byte_unchecked(b'?');
    assert_eq!(expected_unknown, alphabet.unknown());

    let expected_gap = AsciiChar::from_byte_unchecked(b'-');
    assert_eq!(expected_gap, alphabet.gap());

    let profile_w = alphabet.get_profile(AsciiChar::from_byte_unchecked(b'W')).unwrap();
    let expected_w = array![1.0, 1.0, 0.0];
    pretty_assert_ulps_eq!(expected_w, profile_w, max_ulps = 4);
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::r(AlphabetName::Nuc, b'R', vec![b'A', b'G'])]
  #[case::y(AlphabetName::Nuc, b'Y', vec![b'C', b'T'])]
  #[case::s(AlphabetName::Nuc, b'S', vec![b'C', b'G'])]
  #[case::w(AlphabetName::Nuc, b'W', vec![b'A', b'T'])]
  #[case::k(AlphabetName::Nuc, b'K', vec![b'G', b'T'])]
  #[case::m(AlphabetName::Nuc, b'M', vec![b'A', b'C'])]
  #[case::d(AlphabetName::Nuc, b'D', vec![b'A', b'G', b'T'])]
  #[case::h(AlphabetName::Nuc, b'H', vec![b'A', b'C', b'T'])]
  #[case::b(AlphabetName::Nuc, b'B', vec![b'C', b'G', b'T'])]
  #[case::v(AlphabetName::Nuc, b'V', vec![b'A', b'C', b'G'])]
  #[case::aa_b(AlphabetName::Aa, b'B', vec![b'N', b'D'])]
  #[case::aa_z(AlphabetName::Aa, b'Z', vec![b'Q', b'E'])]
  #[case::aa_j(AlphabetName::Aa, b'J', vec![b'L', b'I'])]
  #[trace]
  fn test_alphabet_ambiguous_mapping(
    #[case] name: AlphabetName,
    #[case] ambig: u8,
    #[case] expected_chars: Vec<u8>,
  ) {
    let alphabet = Alphabet::new(name).unwrap();
    let set = alphabet.char_to_set(AsciiChar::from_byte_unchecked(ambig));
    assert_eq!(expected_chars.len(), set.len());
    for c in expected_chars {
      assert!(set.contains(AsciiChar::from_byte_unchecked(c)));
    }
  }

  #[test]
  fn test_alphabet_set_to_char_canonical_roundtrip() {
    let alphabet = Alphabet::new(AlphabetName::Nuc).unwrap();
    for c in alphabet.canonical() {
      let set = alphabet.char_to_set(c);
      let back = alphabet.set_to_char(set);
      assert_eq!(c, back);
    }
  }

  #[rstest]
  #[case::nuc(AlphabetName::Nuc)]
  #[case::aa(AlphabetName::Aa)]
  #[case::aa_no_stop(AlphabetName::AaNoStop)]
  #[trace]
  fn test_alphabet_profile_index_consistency(#[case] name: AlphabetName) {
    let alphabet = Alphabet::new(name).unwrap();
    for c in alphabet.canonical() {
      let index = alphabet.index(c).unwrap();
      let profile = alphabet.get_profile(c).unwrap();
      pretty_assert_ulps_eq!(1.0, profile[index], max_ulps = 4);

      for j in 0..alphabet.n_canonical() {
        if j != index {
          pretty_assert_ulps_eq!(0.0, profile[j], max_ulps = 4);
        }
      }

      let roundtrip = alphabet.char(index);
      assert_eq!(c, roundtrip, "char(index({c})) should roundtrip");
    }
  }
}
