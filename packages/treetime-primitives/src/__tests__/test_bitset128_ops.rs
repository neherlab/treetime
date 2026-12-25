#[cfg(test)]
mod tests {
  use crate::{BitSet128, bitset128};
  use pretty_assertions::assert_eq;
  use rstest::rstest;

  #[rustfmt::skip]
  #[rstest]
  #[case::add(           |a, b| a + b,                bitset128!{'a', 'b', 'c'})]
  #[case::or(            |a, b| a | b,                bitset128!{'a', 'b', 'c'})]
  #[case::and(           |a, b| a & b,                bitset128!{'b'})]
  #[case::sub(           |a, b| a - b,                bitset128!{'a'})]
  #[case::xor(           |a, b| a ^ b,                bitset128!{'a', 'c'})]
  #[case::add_assign(    |mut a, b| { a += b; a },   bitset128!{'a', 'b', 'c'})]
  #[case::or_assign(     |mut a, b| { a |= b; a },   bitset128!{'a', 'b', 'c'})]
  #[case::and_assign(    |mut a, b| { a &= b; a },   bitset128!{'b'})]
  #[case::sub_assign(    |mut a, b| { a -= b; a },   bitset128!{'a'})]
  #[case::xor_assign(    |mut a, b| { a ^= b; a },   bitset128!{'a', 'c'})]
  fn test_bitset128_set_operators_apply_their_set_operation(
    #[case] op: fn(BitSet128, BitSet128) -> BitSet128,
    #[case] expected: BitSet128,
  ) {
    assert_eq!(expected, op(bitset128! {'a', 'b'}, bitset128! {'b', 'c'}));
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::add_absent(         |a| a + b'c',             bitset128!{'a', 'b', 'c'})]
  #[case::add_present(        |a| a + b'b',             bitset128!{'a', 'b'})]
  #[case::or_absent(          |a| a | b'c',             bitset128!{'a', 'b', 'c'})]
  #[case::or_present(         |a| a | b'b',             bitset128!{'a', 'b'})]
  #[case::and_present(        |a| a & b'b',             bitset128!{'b'})]
  #[case::and_absent(         |a| a & b'c',             bitset128!{})]
  #[case::sub_present(        |a| a - b'b',             bitset128!{'a'})]
  #[case::sub_absent(         |a| a - b'c',             bitset128!{'a', 'b'})]
  #[case::xor_present(        |a| a ^ b'b',             bitset128!{'a'})]
  #[case::xor_absent(         |a| a ^ b'c',             bitset128!{'a', 'b', 'c'})]
  #[case::char_add_set(       |a| b'c' + a,             bitset128!{'a', 'b', 'c'})]
  #[case::add_assign_absent(  |mut a| { a += b'c'; a }, bitset128!{'a', 'b', 'c'})]
  #[case::add_assign_present( |mut a| { a += b'b'; a }, bitset128!{'a', 'b'})]
  #[case::or_assign_absent(   |mut a| { a |= b'c'; a }, bitset128!{'a', 'b', 'c'})]
  #[case::or_assign_present(  |mut a| { a |= b'b'; a }, bitset128!{'a', 'b'})]
  #[case::and_assign_present( |mut a| { a &= b'b'; a }, bitset128!{'b'})]
  #[case::and_assign_absent(  |mut a| { a &= b'c'; a }, bitset128!{})]
  #[case::sub_assign_present( |mut a| { a -= b'b'; a }, bitset128!{'a'})]
  #[case::sub_assign_absent(  |mut a| { a -= b'c'; a }, bitset128!{'a', 'b'})]
  #[case::xor_assign_present( |mut a| { a ^= b'b'; a }, bitset128!{'a'})]
  fn test_bitset128_char_operators_apply_their_set_operation(
    #[case] op: fn(BitSet128) -> BitSet128,
    #[case] expected: BitSet128,
  ) {
    assert_eq!(expected, op(bitset128! {'a', 'b'}));
  }
}
