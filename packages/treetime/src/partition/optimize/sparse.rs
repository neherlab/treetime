use crate::gtr::gtr::GTR;
use crate::partition::marginal::sparse::edge_profiles::visit_edge_profiles;
use crate::partition::storage::sparse::INLINE_STATES;
use crate::partition::storage::sparse::{SparseEdgeBackward, SparseEdgeForward};
use eyre::Report;
use indexmap::IndexMap;
use ndarray::{Array1, ArrayView1, aview1};
use smallvec::SmallVec;
use treetime_utils::cast::ToF64Exact;

pub(crate) fn get_coefficients(
  gtr: &GTR,
  backward: &SparseEdgeBackward,
  forward: &SparseEdgeForward,
) -> Result<PartitionContribution, Report> {
  let mut site_contributions =
    GroupedSiteContributions::with_capacity(forward.msg_to_child.variable.len() + forward.msg_to_child.fixed.len());
  visit_edge_profiles(backward, forward, |pair| {
    site_contributions.add(
      pair.count.to_f64_exact(),
      aview1(pair.subtree).dot(gtr.v()) * aview1(pair.outside).dot(&gtr.v_inv().t()),
    );
  })?;
  Ok(PartitionContribution::new(site_contributions.into_vec(), gtr))
}

pub struct PartitionContribution {
  pub(crate) site_contributions: Vec<SiteContribution>,
  pub(crate) rate_eigvals: Array1<f64>,
  pub(crate) certified_decay_rate: Option<f64>,
}

impl PartitionContribution {
  pub(crate) fn sites(&self) -> impl Iterator<Item = (f64, ArrayView1<'_, f64>)> {
    self
      .site_contributions
      .iter()
      .map(|site| (site.multiplicity, site.coefficients.view()))
  }

  pub(crate) fn new(site_contributions: Vec<SiteContribution>, gtr: &GTR) -> Self {
    Self {
      site_contributions,
      rate_eigvals: gtr.rate_eigvals(),
      certified_decay_rate: gtr.certified_decay_rate(),
    }
  }
}

pub(crate) struct GroupedSiteContributions {
  sites: IndexMap<SmallVec<[u64; INLINE_STATES]>, SiteContribution>,
}

impl GroupedSiteContributions {
  pub(crate) fn with_capacity(capacity: usize) -> Self {
    Self {
      sites: IndexMap::with_capacity(capacity),
    }
  }

  pub(crate) fn add(&mut self, multiplicity: f64, coefficients: Array1<f64>) {
    let bits = coefficients.iter().map(|value| value.to_bits()).collect();
    self
      .sites
      .entry(bits)
      .and_modify(|site| site.multiplicity += multiplicity)
      .or_insert(SiteContribution {
        multiplicity,
        coefficients,
      });
  }

  pub(crate) fn into_vec(self) -> Vec<SiteContribution> {
    self.sites.into_values().collect()
  }
}

pub struct SiteContribution {
  pub(crate) multiplicity: f64,
  pub(crate) coefficients: Array1<f64>,
}
