use derive_more::{Display, Error};
use deser::adapters::TryFromInto;
use deser::{Deserialize, Serialize};
use schemars::{JsonSchema, Schema, SchemaGenerator, json_schema};
use std::borrow::Cow;
use std::num::ParseIntError;
use std::str::FromStr;

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Display, Serialize, Deserialize)]
#[deser(as = TryFromInto<u8>)]
pub struct BranchLengthDigits(u8);

impl BranchLengthDigits {
  pub const MIN: u8 = 1;

  pub const MAX: u8 = 17;

  pub fn new(digits: u8) -> Result<Self, InvalidBranchLengthDigits> {
    if !(Self::MIN..=Self::MAX).contains(&digits) {
      return Err(InvalidBranchLengthDigits {
        digits: digits.to_string(),
        cause: None,
      });
    }
    Ok(Self(digits))
  }

  pub fn get(self) -> u8 {
    self.0
  }
}

impl TryFrom<u8> for BranchLengthDigits {
  type Error = InvalidBranchLengthDigits;

  fn try_from(digits: u8) -> Result<Self, InvalidBranchLengthDigits> {
    Self::new(digits)
  }
}

impl From<BranchLengthDigits> for u8 {
  fn from(digits: BranchLengthDigits) -> Self {
    digits.0
  }
}

impl FromStr for BranchLengthDigits {
  type Err = InvalidBranchLengthDigits;

  fn from_str(text: &str) -> Result<Self, InvalidBranchLengthDigits> {
    let digits = text.trim().parse::<u8>().map_err(|err| InvalidBranchLengthDigits {
      digits: text.to_owned(),
      cause: Some(err),
    })?;
    Self::new(digits)
  }
}

impl JsonSchema for BranchLengthDigits {
  fn inline_schema() -> bool {
    true
  }

  fn schema_name() -> Cow<'static, str> {
    Cow::Borrowed("BranchLengthDigits")
  }

  fn json_schema(_generator: &mut SchemaGenerator) -> Schema {
    json_schema!({
      "type": "integer",
      "format": "uint8",
      "minimum": Self::MIN,
      "maximum": Self::MAX,
    })
  }
}

#[derive(Clone, Debug, PartialEq, Eq, Display, Error)]
#[display(
  "'{digits}' is not a number of significant digits from {} to {}: 17 digits keep every branch length exact",
  BranchLengthDigits::MIN,
  BranchLengthDigits::MAX
)]
pub struct InvalidBranchLengthDigits {
  #[error(not(source))]
  pub digits: String,
  #[error(source)]
  pub cause: Option<ParseIntError>,
}
