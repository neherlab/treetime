use crate::gtr::gtr::GTR;
use eyre::Report;
use getset::{Getters, MutGetters};

#[derive(Clone, Debug, PartialEq, Getters, MutGetters)]
pub struct PartitionModel {
  #[getset(get = "pub", get_mut = "pub(crate)")]
  gtr: GTR,
}

impl PartitionModel {
  pub fn new(gtr: GTR) -> Self {
    Self { gtr }
  }

  #[must_use]
  pub fn with_gtr(self, gtr: GTR) -> Self {
    Self { gtr }
  }

  pub(crate) fn with_mu(mut self, mu: f64) -> Result<Self, Report> {
    self.gtr.set_mu(mu)?;
    Ok(self)
  }
}

impl From<GTR> for PartitionModel {
  fn from(gtr: GTR) -> Self {
    Self::new(gtr)
  }
}
