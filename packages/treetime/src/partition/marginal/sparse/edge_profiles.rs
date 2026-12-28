use crate::partition::storage::sparse::{
  SiteProfile, SparseEdgeBackward, SparseEdgeForward, SparseEdgeObs, SparseSeqDistribution,
};
use eyre::{OptionExt, Report};
use itertools::izip;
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
  let no_data = &backward.child_no_data;
  let mut subtree_rows = subtree
    .variable
    .iter()
    .filter(|(pos, _)| !range_contains(no_data, **pos))
    .peekable();
  let mut edge_changes = changes
    .iter()
    .filter(|(pos, _)| !range_contains(no_data, **pos))
    .peekable();
  let unlisted = |pos: usize| {
    make_internal_report!("Position {pos} has an explicit row in the subtree or a change on the edge, but none outside")
  };
  let mut listed = Listed::new();
  let mut covered = 0;
  // The message towards the child lists every site that the child lists and every change on the edge, so its explicit
  // sites are all the explicit sites of the edge; the subtree rows and the changes are walked along to check that.
  for (&pos, a) in &outside.variable {
    if range_contains(no_data, pos) {
      continue;
    }
    if let Some((&missed, _)) = subtree_rows.next_if(|(other, _)| **other < pos) {
      return Err(unlisted(missed));
    }
    if let Some((&missed, _)) = edge_changes.next_if(|(other, _)| **other < pos) {
      return Err(unlisted(missed));
    }
    let b = subtree_rows.next_if(|(other, _)| **other == pos).map(|(_, b)| b);
    // The state of the child selects the subtree row: the query of a change, or else the label of either side.
    let child = edge_changes
      .next_if(|(other, _)| **other == pos)
      .map_or_else(|| b.map_or(a.state, |site| site.state), |(_, &(_, qry))| qry);
    // A site listed outside alone is part of a shared row of the subtree, which stands for one site less.
    if b.is_none() {
      *listed.entry((subtree.shared.ranged.index_at(pos), child)).or_default() += 1;
    }
    visit(EdgeProfilePair {
      count: 1,
      outside: with_prior(a.dis, pi),
      subtree: match b {
        Some(site) => site.dis,
        None => subtree.profile_at(pos, child).ok_or_eyre("Missing subtree profile")?,
      },
    });
    covered += 1;
  }
  if let Some((&missed, _)) = subtree_rows.next() {
    return Err(unlisted(missed));
  }
  if let Some((&missed, _)) = edge_changes.next() {
    return Err(unlisted(missed));
  }
  visit_shared_pairs(outside, subtree, no_data, pi, &listed, |pair| {
    if pair.count > 0 {
      covered += pair.count;
      visit(pair);
    }
  })?;
  Ok(covered)
}

/// The number of sites listed outside alone that a shared row of the subtree stands for, by table (none for the
/// default) and state.
type Listed = BTreeMap<(Option<usize>, AsciiChar), usize>;

fn visit_shared_pairs<'a>(
  outside: &'a SparseSeqDistribution,
  subtree: &'a SparseSeqDistribution,
  child_no_data: &[(usize, usize)],
  pi: &Array1<f64>,
  listed: &Listed,
  mut visit: impl FnMut(EdgeProfilePair<'a>),
) -> Result<(), Report> {
  let mut taken: Vec<BTreeMap<AsciiChar, usize>> = vec![BTreeMap::new(); subtree.shared.ranged.tables().len()];
  // Every explicitly visited site has an explicit row outside, so the outside counts leave out all of them.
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
        let count = shared.count;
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
        let listed = listed.get(&(Some(index), shared.state)).copied().unwrap_or(0);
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
