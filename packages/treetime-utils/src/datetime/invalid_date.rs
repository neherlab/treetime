#[derive(Clone, Debug, PartialEq, Eq)]
pub struct InvalidDate {
  pub reason: String,
}

impl InvalidDate {
  pub fn new(reason: impl Into<String>) -> Self {
    Self { reason: reason.into() }
  }
}
