use crate::gtr::gtr::GTR;
use crate::partition::storage::sparse::INLINE_STATES;
use crate::partition::storage::sparse::{SparseEdgeBackward, SparseEdgeForward, SparseEdgeObs};
use crate::seq::mutation::Sub;
use eyre::{OptionExt, Report};
use indexmap::IndexMap;
use itertools::Itertools;
use ndarray::{Array1, aview1};
use smallvec::SmallVec;
use std::collections::BTreeMap;
use std::iter::zip;
use treetime_utils::cast::ToF64Exact;

pub(crate) fn get_coefficients(
  gtr: &GTR,
  backward: &SparseEdgeBackward,
  forward: &SparseEdgeForward,
  edge_obs: &SparseEdgeObs,
) -> Result<PartitionContribution, Report> {
  let msg_to_child = &forward.msg_to_child;
  let msg_to_parent = &backward.msg_to_parent;

  let variable_positions: Vec<usize> = msg_to_child
    .variable
    .keys()
    .copied()
    .chain(msg_to_parent.variable.keys().copied())
    .chain(edge_obs.fitch_subs().iter().map(Sub::pos))
    .unique()
    .collect();

  let mut fitch_states = BTreeMap::new();
  for sub in edge_obs.fitch_subs() {
    fitch_states.entry(sub.pos()).or_insert_with(|| (sub.reff(), sub.qry()));
  }

  let variable_states = variable_positions
    .iter()
    .map(|pos| -> Result<_, Report> {
      if let Some(&states) = fitch_states.get(pos) {
        Ok(states)
      } else {
        let parent = msg_to_child
          .variable
          .get(*pos)
          .or_else(|| msg_to_parent.variable.get(*pos))
          .ok_or_eyre("Unable to find msg_to_parent")?
          .state;
        let child = msg_to_parent
          .variable
          .get(*pos)
          .or_else(|| msg_to_child.variable.get(*pos))
          .ok_or_eyre("Unable to find msg_to_child")?
          .state;
        Ok((parent, child))
      }
    })
    .collect::<Result<Vec<_>, Report>>()?;

  let mut site_contributions =
    GroupedSiteContributions::with_capacity(variable_positions.len() + msg_to_child.fixed.len());
  for (&pos, (parent_state, child_state)) in zip(&variable_positions, variable_states) {
    let parent = msg_to_child
      .profile_at(pos, parent_state)
      .ok_or_eyre("The message to the child has no profile of a listed site")?;
    let child = msg_to_parent
      .profile_at(pos, child_state)
      .ok_or_eyre("The message to the parent has no profile of a listed site")?;
    site_contributions.add(1.0, aview1(child).dot(gtr.v()) * aview1(parent).dot(&gtr.v_inv().t()));
  }
  // Away from the substitutions of the edge, the child has the state of the parent
  let child_state = |pos: usize, parent_state| fitch_states.get(&pos).map_or(parent_state, |&(_, child)| child);
  for pair in msg_to_child.fixed_pairs(msg_to_parent, child_state) {
    site_contributions.add(
      pair.count.to_f64_exact(),
      aview1(pair.subtree).dot(gtr.v()) * aview1(pair.outside).dot(&gtr.v_inv().t()),
    );
  }
  Ok(PartitionContribution::new(site_contributions.into_vec(), gtr))
}

pub struct PartitionContribution {
  pub(crate) site_contributions: Vec<SiteContribution>,
  pub(crate) rate_eigvals: Array1<f64>,
  pub(crate) certified_decay_rate: Option<f64>,
}

impl PartitionContribution {
  pub(crate) fn new(site_contributions: Vec<SiteContribution>, gtr: &GTR) -> Self {
    Self {
      site_contributions,
      rate_eigvals: gtr.rate_eigvals(),
      certified_decay_rate: gtr.certified_decay_rate(),
    }
  }

  pub(crate) fn mixture(site_contributions: Vec<SiteContribution>, rate_eigvals: Array1<f64>) -> Self {
    Self {
      site_contributions,
      rate_eigvals,
      certified_decay_rate: None,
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
