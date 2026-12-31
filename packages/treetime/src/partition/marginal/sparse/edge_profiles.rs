use crate::alphabet::alphabet::Alphabet;
use crate::partition::storage::composition_index::{CompositionIndex, CompositionMode};
use crate::partition::storage::sparse::{
  SiteProfile, SparseEdgeBackward, SparseEdgeForward, SparseEdgeObs, SparseSeqDistribution,
};
use eyre::{OptionExt, Report};
use itertools::izip;
use ndarray::Array1;
use std::collections::BTreeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_primitives::AsciiChar;
use treetime_utils::interval::range::range_contains;

#[expect(clippy::too_many_arguments, reason = "edge pairing needs both sides and composition index")]
pub(crate) fn visit_edge_profiles(
  composition: &CompositionIndex,
  alphabet: &Alphabet,
  length: usize,
  parent: GraphNodeKey,
  child: GraphNodeKey,
  backward: &SparseEdgeBackward,
  forward: &SparseEdgeForward,
  obs: &SparseEdgeObs,
  pi: &Array1<f64>,
  mut visit: impl FnMut(EdgeProfilePair<'_>),
) -> Result<usize, Report> {
  let outside = &forward.msg_to_child;
  let subtree = &backward.msg_to_parent;
  let no_data = &backward.child_no_data;

  // Build sorted edge changes (pos -> (upper, lower)), with insertion changes taking precedence over fitch subs.
  let mut changes: BTreeMap<usize, (AsciiChar, AsciiChar)> = BTreeMap::new();
  for sub in obs.fitch_subs() {
    if !range_contains(no_data, sub.pos()) {
      changes.insert(sub.pos(), (sub.reff(), sub.qry()));
    }
  }
  if let Some(inserted) = forward.insertion_changes.as_deref() {
    for &(pos, upper, lower) in inserted {
      if !range_contains(no_data, pos) {
        changes.insert(pos, (upper, lower));
      }
    }
  }

  let mut outside_rows = outside
    .variable
    .iter()
    .filter(|(pos, _)| !range_contains(no_data, **pos))
    .peekable();
  let mut subtree_rows = subtree
    .variable
    .iter()
    .filter(|(pos, _)| !range_contains(no_data, **pos))
    .peekable();
  let mut edge_changes = changes.iter().peekable();

  let mut listed: Vec<usize> = Vec::new();
  let mut covered = 0;

  loop {
    let next_pos = [
      outside_rows.peek().map(|&(&p, _)| p),
      subtree_rows.peek().map(|&(&p, _)| p),
      edge_changes.peek().map(|&(&p, _)| p),
    ]
    .into_iter()
    .flatten()
    .min();
    let Some(pos) = next_pos else {
      break;
    };
    let a = outside_rows.next_if(|&(&p, _)| p == pos).map(|(_, v)| v);
    let b = subtree_rows.next_if(|&(&p, _)| p == pos).map(|(_, v)| v);
    let ch = edge_changes.next_if(|&(&p, _)| p == pos).map(|(_, &pair)| pair);

    let out_dis = if let Some(site) = a {
      site.dis
    } else {
      let parent_state = match ch.map(|(upper, _)| upper).filter(|&s| alphabet.is_canonical(s)) {
        Some(state) => state,
        None => composition
          .state_at(alphabet, parent, CompositionMode::Ancestral, pos)?
          .ok_or_eyre("Missing canonical parent state for shared outside profile")?,
      };
      outside
        .shared
        .at(pos)
        .get(parent_state)
        .map(|shared| shared.dis.as_slice())
        .ok_or_eyre("Missing outside profile")?
    };
    let sub_dis = if let Some(site) = b {
      site.dis
    } else {
      let child_state = match ch.map(|(_, lower)| lower).filter(|&s| alphabet.is_canonical(s)) {
        Some(state) => state,
        None => composition
          .state_at(alphabet, child, CompositionMode::Ancestral, pos)?
          .ok_or_eyre("Missing canonical child state for shared subtree profile")?,
      };
      subtree
        .shared
        .at(pos)
        .get(child_state)
        .map(|shared| shared.dis.as_slice())
        .ok_or_eyre("Missing subtree profile")?
    };

    listed.push(pos);
    visit(EdgeProfilePair {
      count: 1,
      outside: with_prior(out_dis, pi),
      subtree: sub_dis,
    });
    covered += 1;
  }

  covered += visit_shared_pairs(
    composition,
    alphabet,
    length,
    child,
    outside,
    subtree,
    no_data,
    &listed,
    pi,
    visit,
  )?;
  Ok(covered)
}

#[expect(clippy::too_many_arguments, reason = "intersects two ranged layouts and counts via index")]
fn visit_shared_pairs<'a>(
  composition: &CompositionIndex,
  alphabet: &Alphabet,
  length: usize,
  child: GraphNodeKey,
  outside: &'a SparseSeqDistribution,
  subtree: &'a SparseSeqDistribution,
  child_no_data: &[(usize, usize)],
  listed: &[usize],
  pi: &Array1<f64>,
  mut visit: impl FnMut(EdgeProfilePair<'a>),
) -> Result<usize, Report> {
  let out_spans = outside.shared.ranged.spans();
  let sub_spans = subtree.shared.ranged.spans();
  let mut pairs: BTreeMap<(Option<usize>, Option<usize>), Vec<(usize, usize)>> = BTreeMap::new();
  let (mut oi, mut si, mut ei) = (0, 0, 0);
  let mut pos = 0;
  while pos < length {
    while ei < child_no_data.len() && child_no_data[ei].1 <= pos {
      ei += 1;
    }
    if let Some(&(es, ee)) = child_no_data.get(ei)
      && es <= pos
    {
      pos = ee;
      continue;
    }
    while oi < out_spans.len() && out_spans[oi].1 <= pos {
      oi += 1;
    }
    while si < sub_spans.len() && sub_spans[si].1 <= pos {
      si += 1;
    }
    let (out_id, next_o) = match out_spans.get(oi) {
      Some(&(s, e, id)) if s <= pos => (Some(id), e),
      Some(&(s, _, _)) => (None, s),
      None => (None, length),
    };
    let (sub_id, next_s) = match sub_spans.get(si) {
      Some(&(s, e, id)) if s <= pos => (Some(id), e),
      Some(&(s, _, _)) => (None, s),
      None => (None, length),
    };
    let next_e = child_no_data.get(ei).map_or(length, |&(s, _)| s);
    let end = length.min(next_o).min(next_s).min(next_e);
    if pos < end {
      let ranges = pairs.entry((out_id, sub_id)).or_default();
      match ranges.last_mut() {
        Some(last) if last.1 == pos => last.1 = end,
        _ => ranges.push((pos, end)),
      }
      pos = end;
    }
  }

  let mut covered = 0;
  for ((out_id, sub_id), ranges) in pairs {
    let counts = composition.count_ranges_clamped(child, CompositionMode::Ancestral, &ranges, listed)?;
    let out_table = out_id.map_or(&outside.shared.default, |id| outside.shared.ranged.profile(id));
    let sub_table = sub_id.map_or(&subtree.shared.default, |id| subtree.shared.ranged.profile(id));
    for (state, count) in alphabet.canonical().zip(counts) {
      if count > 0
        && let (Some(out_row), Some(sub_row)) = (out_table.get(state), sub_table.get(state))
      {
        covered += count;
        visit(EdgeProfilePair {
          count,
          outside: with_prior(&out_row.dis, pi),
          subtree: &sub_row.dis,
        });
      }
    }
  }
  Ok(covered)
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
