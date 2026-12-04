use crate::gtr::get_gtr::{GtrModel, UNIT_RATE};
use crate::gtr::gtr::GTR;
use eyre::Report;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum RateRule {
  Fitted,
  Unit,
  Estimated,
}

impl RateRule {
  pub(crate) const fn for_partition_count(partition_count: usize) -> Self {
    if partition_count == 1 { Self::Unit } else { Self::Fitted }
  }

  pub(crate) fn apply(self, gtr: &mut GTR) -> Result<(), Report> {
    match self {
      Self::Fitted | Self::Estimated => Ok(()),
      Self::Unit => gtr.set_mu(UNIT_RATE),
    }
  }

  pub(crate) const fn estimates(self, model: &GtrModel) -> bool {
    matches!(self, Self::Estimated) && model.given_mu().is_none()
  }
}
