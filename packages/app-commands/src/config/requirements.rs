#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Requirement {
  pub setting: &'static str,
  pub requires: &'static str,
}
