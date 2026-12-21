use crate::partition::storage::sparse::{SparseEdgeBackward, SparseEdgeForward, SparseEdgeObs, SparseSeqDistribution};
use crate::seq::mutation::Sub;
use eyre::{OptionExt, Report};
use itertools::Itertools;
use std::collections::BTreeMap;
use treetime_primitives::AsciiChar;
use treetime_utils::interval::range::range_contains;
use treetime_utils::make_internal_report;

pub(crate) fn visit_edge_profiles(
  backward: &SparseEdgeBackward,
  forward: &SparseEdgeForward,
  obs: &SparseEdgeObs,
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
      outside: outside.profile_at(pos, parent).ok_or_eyre("Missing outside profile")?,
      subtree: subtree.profile_at(pos, child).ok_or_eyre("Missing subtree profile")?,
    });
    covered += 1;
  }
  let child_state = |pos: usize, state| changes.get(&pos).map_or(state, |&(_, child)| child);
  visit_fixed_pairs(outside, subtree, child_state, |pair| {
    if pair.count > 0 {
      covered += pair.count;
      visit(pair);
    }
  })?;
  Ok(covered)
}

fn visit_fixed_pairs<'a>(
  outside: &'a SparseSeqDistribution,
  subtree: &'a SparseSeqDistribution,
  child_state: impl Fn(usize, AsciiChar) -> AsciiChar,
  mut visit: impl FnMut(EdgeProfilePair<'a>),
) -> Result<(), Report> {
  let mut taken: Vec<BTreeMap<AsciiChar, usize>> = vec![BTreeMap::new(); subtree.partial.len()];
  for group in outside.partial.iter() {
    let &(start, _) = group
      .ranges
      .first()
      .ok_or_else(|| make_internal_report!("An outside group of the edge has no sites"))?;
    let subtree_group = subtree.group_at(start);
    let subtree_fixed = subtree.fixed_profiles_at(start);
    for fixed in group.fixed.iter() {
      if let Some(child) = subtree_fixed.get(fixed.state) {
        let listed = listed_by(subtree, outside, &group.ranges, fixed.state, |_, label| label);
        let count = fixed.count.checked_sub(listed).ok_or_else(|| {
          make_internal_report!(
            "{listed} listed sites exceed the {} sites of state {} in the outside group from position {start}",
            fixed.count,
            fixed.state
          )
        })?;
        if let Some(subtree_group) = subtree_group {
          *taken[subtree_group].entry(fixed.state).or_default() += count;
        }
        visit(EdgeProfilePair {
          count,
          outside: &fixed.dis,
          subtree: &child.dis,
        });
      }
    }
  }
  for fixed in outside.fixed.iter() {
    let Some(child) = subtree.fixed.get(fixed.state) else {
      continue;
    };
    let mut remaining = fixed.count;
    for (index, group) in subtree.partial.iter().enumerate() {
      if let Some(child_group) = group.fixed.get(fixed.state) {
        let listed = listed_by(outside, subtree, &group.ranges, fixed.state, &child_state);
        let paired = taken[index].get(&fixed.state).copied().unwrap_or(0);
        let count = child_group.count.checked_sub(listed + paired).ok_or_else(|| {
          make_internal_report!(
            "{listed} listed and {paired} paired sites exceed the {} sites of state {} in subtree group {index}",
            child_group.count,
            fixed.state
          )
        })?;
        remaining = remaining.checked_sub(count).ok_or_else(|| {
          make_internal_report!(
            "{count} sites of state {} in subtree group {index} exceed the {remaining} sites left in the outside default profile",
            fixed.state
          )
        })?;
        visit(EdgeProfilePair {
          count,
          outside: &fixed.dis,
          subtree: &child_group.dis,
        });
      }
    }
    visit(EdgeProfilePair {
      count: remaining,
      outside: &fixed.dis,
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

#[derive(Clone, Debug)]
pub(crate) struct EdgeProfilePair<'a> {
  pub(crate) count: usize,
  pub(crate) outside: &'a [f64],
  pub(crate) subtree: &'a [f64],
}
