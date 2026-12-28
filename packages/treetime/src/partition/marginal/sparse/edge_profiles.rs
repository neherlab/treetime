use crate::partition::storage::sparse::{
  SiteProfile, SparseEdgeBackward, SparseEdgeForward, SparseEdgeObs, SparseSeqDistribution,
};
use crate::seq::mutation::Sub;
use eyre::{OptionExt, Report};
use itertools::{Itertools, izip};
use ndarray::Array1;
use std::collections::BTreeMap;
use treetime_primitives::AsciiChar;
use treetime_utils::interval::range::range_contains;
use treetime_utils::make_internal_report;

pub(crate) fn visit_edge_profiles(
  backward: &SparseEdgeBackward,
  forward: &SparseEdgeForward,
  obs: &SparseEdgeObs,
  pi: &Array1<f64>,
  mut visit: impl FnMut(EdgeProfilePair<'_>),
) -> Result<usize, Report> {
  let outside = &forward.msg_to_child;
  let subtree = &backward.msg_to_parent;
  let changes = obs
    .fitch_subs()
    .iter()
    .map(|sub| (sub.pos(), (sub.reff(), sub.qry())))
    .collect::<BTreeMap<_, _>>();
  let positions = outside
    .variable
    .keys()
    .copied()
    .chain(subtree.variable.keys().copied())
    .chain(obs.fitch_subs().iter().map(Sub::pos))
    .sorted_unstable()
    .dedup();
  let mut covered = 0;
  for pos in positions {
    if range_contains(&backward.child_no_data, pos) {
      continue;
    }
    let (parent, child) = if let Some(&states) = changes.get(&pos) {
      states
    } else {
      let a = outside.variable.get(pos);
      let b = subtree.variable.get(pos);
      let state = a.as_ref().or(b.as_ref()).ok_or_eyre("Missing explicit site")?.state;
      (state, b.map_or(state, |site| site.state))
    };
    visit(EdgeProfilePair {
      count: 1,
      outside: with_prior(
        outside.profile_at(pos, parent).ok_or_eyre("Missing outside profile")?,
        pi,
      ),
      subtree: subtree.profile_at(pos, child).ok_or_eyre("Missing subtree profile")?,
    });
    covered += 1;
  }
  let child_state = |pos: usize, state| changes.get(&pos).map_or(state, |&(_, child)| child);
  visit_shared_pairs(outside, subtree, &backward.child_no_data, pi, child_state, |pair| {
    if pair.count > 0 {
      covered += pair.count;
      visit(pair);
    }
  })?;
  Ok(covered)
}

fn visit_shared_pairs<'a>(
  outside: &'a SparseSeqDistribution,
  subtree: &'a SparseSeqDistribution,
  child_no_data: &[(usize, usize)],
  pi: &Array1<f64>,
  child_state: impl Fn(usize, AsciiChar) -> AsciiChar,
  mut visit: impl FnMut(EdgeProfilePair<'a>),
) -> Result<(), Report> {
  let mut taken: Vec<BTreeMap<AsciiChar, usize>> = vec![BTreeMap::new(); subtree.shared.ranged.tables().len()];
  for group in outside.shared.ranged.tables() {
    let &(start, _) = group
      .ranges
      .first()
      .ok_or_else(|| make_internal_report!("An outside group of the edge has no sites"))?;
    // Rows where the subtree has no data keep their multiplicities but contribute nothing to the edge.
    if range_contains(child_no_data, start) {
      continue;
    }
    let subtree_group = subtree.shared.ranged.index_at(start);
    let subtree_shared = subtree.shared.at(start);
    for shared in group.profiles.iter() {
      if let Some(child) = subtree_shared.get(shared.state) {
        let listed = listed_by(subtree, outside, &group.ranges, shared.state, |_, label| label);
        let count = shared.count.checked_sub(listed).ok_or_else(|| {
          make_internal_report!(
            "{listed} listed sites exceed the {} sites of state {} in the outside group from position {start}",
            shared.count,
            shared.state
          )
        })?;
        if let Some(subtree_group) = subtree_group {
          *taken[subtree_group].entry(shared.state).or_default() += count;
        }
        visit(EdgeProfilePair {
          count,
          outside: with_prior(&shared.dis, pi),
          subtree: &child.dis,
        });
      }
    }
  }
  for shared in outside.shared.default.iter() {
    let Some(child) = subtree.shared.default.get(shared.state) else {
      continue;
    };
    let mut remaining = shared.count;
    for (index, group) in subtree.shared.ranged.tables().iter().enumerate() {
      if let Some(child_group) = group.profiles.get(shared.state) {
        let listed = listed_by(outside, subtree, &group.ranges, shared.state, &child_state);
        let paired = taken[index].get(&shared.state).copied().unwrap_or(0);
        let count = child_group.count.checked_sub(listed + paired).ok_or_else(|| {
          make_internal_report!(
            "{listed} listed and {paired} paired sites exceed the {} sites of state {} in subtree group {index}",
            child_group.count,
            shared.state
          )
        })?;
        remaining = remaining.checked_sub(count).ok_or_else(|| {
          make_internal_report!(
            "{count} sites of state {} in subtree group {index} exceed the {remaining} sites left in the outside default profile",
            shared.state
          )
        })?;
        visit(EdgeProfilePair {
          count,
          outside: with_prior(&shared.dis, pi),
          subtree: &child_group.dis,
        });
      }
    }
    visit(EdgeProfilePair {
      count: remaining,
      outside: with_prior(&shared.dis, pi),
      subtree: &child.dis,
    });
  }
  Ok(())
}

fn listed_by(
  other: &SparseSeqDistribution,
  own: &SparseSeqDistribution,
  ranges: &[(usize, usize)],
  state: AsciiChar,
  own_state: impl Fn(usize, AsciiChar) -> AsciiChar,
) -> usize {
  ranges
    .iter()
    .flat_map(|&(start, end)| other.variable.in_range(start, end))
    .filter(|&(pos, label)| !own.variable.contains_key(pos) && own_state(pos, label) == state)
    .count()
}

/// The rows on the two sides of an edge for `count` sites: the outside row includes the prior, the subtree row not.
#[derive(Clone, Debug)]
pub(crate) struct EdgeProfilePair<'a> {
  pub(crate) count: usize,
  pub(crate) outside: SiteProfile,
  pub(crate) subtree: &'a [f64],
}

fn with_prior(dis: &[f64], pi: &Array1<f64>) -> SiteProfile {
  izip!(dis, pi).map(|(&value, &p)| value * p).collect()
}
