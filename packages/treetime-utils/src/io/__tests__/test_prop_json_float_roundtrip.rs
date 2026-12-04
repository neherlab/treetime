#[cfg(test)]
mod tests {
  use crate::io::json::{JsonPretty, json_read_str, json_write_str};
  use proptest::prelude::{ProptestConfig, prop_assert_eq, proptest};

  proptest! {
    #![proptest_config(ProptestConfig::with_cases(10_000))]

    #[test]
    fn test_prop_json_float_roundtrip(value in generators::gen_finite_f64()) {
      let text = json_write_str(&value, JsonPretty(false)).expect("a finite number writes as JSON");
      let actual: f64 = json_read_str(&text).expect("the written number reads back");
      prop_assert_eq!(value.to_bits(), actual.to_bits(), "text: {}", text);
    }
  }

  mod generators {
    use proptest::prelude::{Just, Strategy, prop_oneof};

    const SMALLEST_NORMAL_BITS: u64 = 0x0010_0000_0000_0000;

    const INFINITY_BITS: u64 = 0x7FF0_0000_0000_0000;

    const SIGN_BIT: u64 = 0x8000_0000_0000_0000;

    pub(super) fn gen_finite_f64() -> impl Strategy<Value = f64> {
      prop_oneof![
        Just(0.0),
        (1..SMALLEST_NORMAL_BITS).prop_map(f64::from_bits),
        (-1e-6..1e-6_f64).prop_map(|offset| 1.0 + offset),
        (SMALLEST_NORMAL_BITS..INFINITY_BITS).prop_map(f64::from_bits),
        (SMALLEST_NORMAL_BITS..INFINITY_BITS).prop_map(|bits| f64::from_bits(bits | SIGN_BIT)),
      ]
    }
  }
}
