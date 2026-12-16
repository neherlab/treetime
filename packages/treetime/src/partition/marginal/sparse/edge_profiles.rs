use crate::partition::storage::sparse::{SparseEdgeBackward, SparseEdgeForward, SparseEdgeObs, SparseSeqDistribution};
use crate::seq::mutation::Sub;
use eyre::{OptionExt, Report};
use itertools::Itertools;
use std::collections::BTreeMap;
use treetime_primitives::AsciiChar;
use treetime_utils::interval::range::range_contains;

/// Visit each informative column once, with a multiplicity for shared profiles.
/// Labels on explicit sites supply the reference on both sides unless the edge
/// changes it. No materialized endpoint sequence is needed.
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

// An outside group refines a single subtree group. Account for this overlap
// before pairing the remaining subtree counts with the default outside profile.
fn visit_fixed_pairs<'a>(
  outside: &'a SparseSeqDistribution,
  subtree: &'a SparseSeqDistribution,
  child_state: impl Fn(usize, AsciiChar) -> AsciiChar,
  mut visit: impl FnMut(EdgeProfilePair<'a>),
) -> Result<(), Report> {
  let mut taken: Vec<BTreeMap<AsciiChar, usize>> = vec![BTreeMap::new(); subtree.partial.len()];
  for group in outside.partial.iter() {
    let start = group.ranges.first().map(|&(start, _)| start);
    let subtree_group = start.and_then(|start| subtree.group_at(start));
    let subtree_fixed = start.map_or(&subtree.fixed, |start| subtree.fixed_profiles_at(start));
    for fixed in group.fixed.iter() {
      if let Some(child) = subtree_fixed.get(fixed.state) {
        let count = fixed
          .count
          .checked_sub(listed_by(subtree, outside, &group.ranges, fixed.state, |_, label| {
            label
          }))
          .ok_or_eyre("Listed sites exceed the outside group count")?;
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
        let count = child_group
          .count
          .checked_sub(listed + paired)
          .ok_or_eyre("Listed and paired sites exceed the subtree group count")?;
        remaining = remaining
          .checked_sub(count)
          .ok_or_eyre("Subtree groups exceed the remaining outside count")?;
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
