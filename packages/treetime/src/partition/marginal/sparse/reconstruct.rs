use crate::alphabet::alphabet::Alphabet;
use crate::partition::history::EdgeEdits;
use crate::partition::marginal::posterior_states::AmbiguityThreshold;
use crate::partition::marginal::sample::{Resolve, resolve_profile};
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::marginal::sparse::path_states::NodeSeq;
use crate::partition::storage::sparse::{
  FixedProfiles, SparseEdgeObs, SparseNodeObs, SparseNodeState, SparseSeqDistribution,
};
use crate::seq::mutation::Sub;
use crate::seq::sink::AmbiguousSites;
use eyre::Report;
use itertools::Itertools;
use ndarray::aview1;
use std::collections::BTreeMap;
use treetime_primitives::{AsciiChar, Seq};
use treetime_utils::interval::range::range_contains;
use treetime_utils::interval::range_difference::range_difference;

pub(crate) fn parsimony_seq(
  mut seq: Seq,
  edge_obs: &SparseEdgeObs,
  node_obs: &SparseNodeObs,
  alphabet: &Alphabet,
) -> Seq {
  EdgeEdits::fitch(edge_obs, alphabet).apply(&mut seq);
  mark_unknown(seq, node_obs, alphabet)
}

pub(crate) fn mark_unknown(mut seq: Seq, node_obs: &SparseNodeObs, alphabet: &Alphabet) -> Seq {
  for &(start, end) in &node_obs.ranges.unknown {
    seq[start..end].fill(alphabet.unknown());
  }
  seq
}

pub(crate) fn fixed_map_changes(
  node: &SparseNodeState,
  sequence: &dyn NodeSeq,
  partition: &PartitionMarginalSparse,
  non_char: &[(usize, usize)],
) -> Result<Vec<Sub>, Report> {
  // Resolve each shared row once. Only visit positions in groups that
  // actually need an override, and keep gaps and unknowns out of the calls.
  let changes = |profiles: &FixedProfiles| {
    profiles
      .iter()
      .filter(|p| p.count > 0)
      .filter_map(|p| {
        let mode = p.mode(&partition.alphabet);
        (mode != p.state).then_some((p.state, mode))
      })
      .collect::<BTreeMap<_, _>>()
  };
  let default = changes(&node.profile.fixed);
  let groups = node.profile.partial.iter().map(|g| changes(&g.fixed)).collect_vec();
  let ranges = if default.is_empty() {
    node
      .profile
      .partial
      .iter()
      .zip(&groups)
      .filter(|(_, changes)| !changes.is_empty())
      .flat_map(|(group, _)| group.ranges.iter().copied())
      .sorted_unstable()
      .collect_vec()
  } else {
    vec![(0, partition.length)]
  };
  let mut result = vec![];
  if !ranges.is_empty() {
    sequence.for_each_state(&range_difference(&ranges, non_char), &mut |pos, state| {
      let modes = node.profile.group_at(pos).map_or(&default, |i| &groups[i]);
      if let Some(&mode) = modes.get(&state)
        && !node.profile.variable.contains_key(pos)
      {
        result.push(Sub::new(state, pos, mode));
      }
    });
  }
  result.into_iter().collect()
}

pub(crate) fn map_seq(node: &SparseNodeState, sequence: &Seq, alphabet: &Alphabet) -> Seq {
  let mut seq = sequence.clone();
  for (&pos, _) in &node.profile.variable {
    if sequence[pos] != alphabet.gap() {
      seq[pos] = node.map_state(pos, sequence[pos], alphabet);
    }
  }
  for change in &node.map_changes {
    seq[change.pos()] = change.qry();
  }
  seq
}

pub(crate) fn map_seq_sampled(
  profile: &SparseSeqDistribution,
  sequence: &Seq,
  alphabet: &Alphabet,
  resolve: &mut Resolve,
  missing: &[(usize, usize)],
) -> Seq {
  let mut seq = sequence.clone();
  // Keep the relative order of supported draws. Missing ranges inherit without drawing.
  for explicit in [true, false] {
    for (pos, &state) in sequence.iter().enumerate() {
      if state != alphabet.gap()
        && !range_contains(missing, pos)
        && explicit == profile.variable.contains_key(pos)
        && let Some(dis) = profile.profile_at(pos, state)
      {
        seq[pos] = alphabet.char(resolve_profile(aview1(dis), resolve));
      }
    }
  }
  seq
}

pub(crate) fn internal_ambiguity(
  profile: &SparseSeqDistribution,
  sequence: &Seq,
  alphabet: &Alphabet,
  threshold: AmbiguityThreshold,
) -> AmbiguousSites {
  let mut sites: AmbiguousSites = profile
    .variable
    .iter()
    .filter(|&(&pos, _)| sequence[pos] != alphabet.gap())
    .filter_map(|(&pos, posterior)| {
      threshold
        .ambiguity_char(&aview1(posterior.dis), alphabet)
        .map(|code| (pos, code))
    })
    .collect();
  let codes = |profiles: &FixedProfiles| -> BTreeMap<AsciiChar, AsciiChar> {
    profiles
      .iter()
      .filter_map(|fixed| {
        threshold
          .ambiguity_char(&aview1(&fixed.dis), alphabet)
          .map(|code| (fixed.state, code))
      })
      .collect()
  };
  let default_codes = codes(&profile.fixed);
  let group_codes = profile.partial.iter().map(|group| codes(&group.fixed)).collect_vec();
  if !default_codes.is_empty() || group_codes.iter().any(|codes| !codes.is_empty()) {
    let shared_sites = sequence
      .iter()
      .enumerate()
      .filter(|&(pos, &state)| state != alphabet.gap() && !profile.variable.contains_key(pos))
      .filter_map(|(pos, state)| {
        let codes = profile
          .group_at(pos)
          .map_or(&default_codes, |group| &group_codes[group]);
        codes.get(state).map(|&code| (pos, code))
      });
    sites.extend(shared_sites);
  }
  sites
}

pub(crate) fn tip_ambiguity(
  profile: &SparseSeqDistribution,
  obs: &SparseNodeObs,
  alphabet: &Alphabet,
  threshold: AmbiguityThreshold,
) -> AmbiguousSites {
  obs
    .fitch
    .ambiguous_calls(alphabet)
    .map(|(pos, _)| pos)
    .filter_map(|pos| {
      let posterior = profile.variable.get(pos)?.dis;
      threshold
        .ambiguity_char(&aview1(posterior), alphabet)
        .map(|code| (pos, code))
    })
    .collect()
}
