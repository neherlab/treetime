use crate::alphabet::alphabet::Alphabet;
use crate::partition::marginal::posterior_states::{AmbiguityThreshold, most_likely_state};
use crate::partition::marginal::sample::{Resolve, resolve_profile};
use crate::partition::marginal::sparse::globally_missing::SitePosterior;
use crate::partition::storage::sparse::{
  FixedProfiles, SparseEdgeForward, SparseEdgeObs, SparseNodeObs, SparseNodeState, SparseSeqDistribution,
};
use crate::seq::mutation::Sub;
use crate::seq::overlay::SeqOverlay;
use crate::seq::sink::AmbiguousSites;
use eyre::Report;
use itertools::Itertools;
use ndarray::{Array1, aview1};
use std::collections::BTreeMap;
use std::sync::Arc;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::node::GraphNodeKey;
use treetime_primitives::{AsciiChar, Seq};
use treetime_utils::interval::range_difference::range_difference;

pub(crate) fn parsimony_seq(
  parent_seq: &Seq,
  edge_obs: &SparseEdgeObs,
  node_obs: &SparseNodeObs,
  alphabet: &Alphabet,
) -> Seq {
  let mut seq = parent_seq.clone();

  for sub in edge_obs.fitch_subs() {
    seq[sub.pos()] = sub.qry();
  }

  for indel in &edge_obs.indels {
    if indel.is_deletion() {
      seq[indel.range.0..indel.range.1].fill(alphabet.gap());
    } else {
      seq[indel.range.0..indel.range.1].copy_from_slice(&indel.seq);
    }
  }

  for r in range_difference(&node_obs.unknown, &node_obs.gaps) {
    seq[r.0..r.1].fill(alphabet.unknown());
  }

  seq
}

pub(crate) fn fixed_map_changes(node: &SparseNodeState, alphabet: &Alphabet) -> Result<Vec<Sub>, Report> {
  let changes = |profiles: &FixedProfiles| profiles.iter().any(|p| p.count > 0 && p.mode(alphabet) != p.state);
  let ranges = if changes(&node.profile.fixed) {
    vec![(0, node.sequence.len())]
  } else {
    node
      .profile
      .partial
      .iter()
      .filter(|group| changes(&group.fixed))
      .flat_map(|group| group.ranges.iter().copied())
      .sorted_unstable()
      .collect_vec()
  };
  ranges
    .iter()
    .flat_map(|&(start, end)| start..end)
    .filter(|&pos| !node.has_posterior_at(pos))
    .filter_map(|pos| {
      let state = node.sequence[pos];
      let mode = node.profile.fixed_at(pos, state)?.mode(alphabet);
      (mode != state).then(|| Sub::new(state, pos, mode))
    })
    .collect()
}

pub(crate) fn map_seq(node: &SparseNodeState, alphabet: &Alphabet) -> Seq {
  map_seq_sampled(node, alphabet, &mut Resolve::Argmax)
}

pub(crate) fn map_seq_overlay(node: &SparseNodeState, alphabet: &Alphabet) -> SeqOverlay {
  let overrides = variable_states(node, alphabet, &mut Resolve::Argmax)
    .merge_by(node.map_changes.iter().map(|s| (s.pos(), s.qry())), |a, b| a.0 < b.0)
    .collect();
  SeqOverlay::new(Arc::clone(&node.sequence), overrides)
}

pub(crate) fn map_seq_sampled(node: &SparseNodeState, alphabet: &Alphabet, resolve: &mut Resolve) -> Seq {
  let mut seq = (*node.sequence).clone();

  if matches!(resolve, Resolve::Argmax) {
    node.globally_missing.write_most_likely(&mut seq, alphabet.gap());
    for (pos, state) in explicit_states(node, alphabet, resolve) {
      seq[pos] = state;
    }
    for change in &node.map_changes {
      seq[change.pos()] = change.qry();
    }
  } else {
    for (pos, state) in variable_states(node, alphabet, resolve) {
      seq[pos] = state;
    }
  }

  if matches!(resolve, Resolve::Sample(_)) {
    for pos in 0..seq.len() {
      if node.has_posterior_at(pos) {
        continue;
      }
      if let Some(fixed) = node.profile.fixed_at(pos, node.sequence[pos]) {
        seq[pos] = alphabet.char(resolve_profile(aview1(&fixed.dis), resolve));
      }
    }
  }

  seq
}

fn variable_states<'a>(
  node: &'a SparseNodeState,
  alphabet: &'a Alphabet,
  resolve: &'a mut Resolve<'_>,
) -> impl Iterator<Item = (usize, AsciiChar)> + 'a {
  node
    .posteriors()
    .filter(|&(pos, _)| !is_gap(node, pos, alphabet))
    .map(move |(pos, posterior)| {
      let state = match posterior {
        SitePosterior::Explicit(var) => alphabet.char(resolve_profile(aview1(var.dis), resolve)),
        SitePosterior::Equilibrium => node.globally_missing.resolve(alphabet, resolve),
      };
      (pos, state)
    })
}

fn explicit_states<'a>(
  node: &'a SparseNodeState,
  alphabet: &'a Alphabet,
  resolve: &'a mut Resolve<'_>,
) -> impl Iterator<Item = (usize, AsciiChar)> + 'a {
  node
    .profile
    .variable
    .iter()
    .filter(|&(&pos, _)| !is_gap(node, pos, alphabet))
    .map(move |(&pos, var)| (pos, alphabet.char(resolve_profile(aview1(var.dis), resolve))))
}

pub(crate) fn reconstruct_leaf_sequence(
  node: &SparseNodeState,
  node_obs: &SparseNodeObs,
  down: Option<&LeafDown<'_>>,
  impute: bool,
  alphabet: &Alphabet,
) -> Seq {
  let mut seq = (*node.sequence).clone();

  for (&pos, states) in &node_obs.fitch.variable {
    seq[pos] = alphabet.set_to_char(*states);
  }

  let (true, Some(down)) = (impute, down) else {
    return seq;
  };

  let unknown_positions = node_obs.unknown.iter().flat_map(|&(start, end)| start..end);
  let ambiguous_positions = node_obs.fitch.variable.keys().copied();
  for pos in unknown_positions.chain(ambiguous_positions) {
    seq[pos] = impute_state(seq[pos], pos, down, alphabet);
  }

  seq
}

pub(crate) fn internal_ambiguity(
  node: &SparseNodeState,
  alphabet: &Alphabet,
  threshold: AmbiguityThreshold,
) -> AmbiguousSites {
  let equilibrium_code = threshold.ambiguity_char(&aview1(node.globally_missing.profile()), alphabet);
  let mut sites: AmbiguousSites = node
    .posteriors()
    .filter(|&(pos, _)| !is_gap(node, pos, alphabet))
    .filter_map(|(pos, posterior)| {
      match posterior {
        SitePosterior::Explicit(var) => threshold.ambiguity_char(&aview1(var.dis), alphabet),
        SitePosterior::Equilibrium => equilibrium_code,
      }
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
  let default_codes = codes(&node.profile.fixed);
  let group_codes = node
    .profile
    .partial
    .iter()
    .map(|group| codes(&group.fixed))
    .collect_vec();
  if !default_codes.is_empty() || group_codes.iter().any(|codes| !codes.is_empty()) {
    let fixed_sites = node
      .sequence
      .iter()
      .enumerate()
      .filter(|&(pos, _)| !node.has_posterior_at(pos))
      .filter_map(|(pos, state)| {
        let codes = node
          .profile
          .group_at(pos)
          .map_or(&default_codes, |group| &group_codes[group]);
        codes.get(state).map(|&code| (pos, code))
      });
    sites.extend(fixed_sites);
  }
  sites
}

pub(crate) fn leaf_ambiguity(
  node: &SparseNodeState,
  node_obs: &SparseNodeObs,
  down: &LeafDown<'_>,
  alphabet: &Alphabet,
  threshold: AmbiguityThreshold,
) -> AmbiguousSites {
  let unknown_positions = node_obs.unknown.iter().flat_map(|&(start, end)| start..end);
  let ambiguous_positions = node_obs.fitch.variable.keys().copied();
  unknown_positions
    .chain(ambiguous_positions)
    .filter_map(|pos| {
      let observed = node_obs
        .fitch
        .variable
        .get(&pos)
        .map_or(node.sequence[pos], |&states| alphabet.set_to_char(states));
      let posterior = down.posterior(observed, pos, alphabet)?;
      threshold.ambiguity_char(&posterior, alphabet).map(|code| (pos, code))
    })
    .collect()
}

pub(crate) fn impute_state(observed: AsciiChar, pos: usize, down: &LeafDown<'_>, alphabet: &Alphabet) -> AsciiChar {
  down
    .posterior(observed, pos, alphabet)
    .and_then(|posterior| most_likely_state(&posterior))
    .map_or(observed, |idx| alphabet.char(idx))
}

fn is_gap(node: &SparseNodeState, pos: usize, alphabet: &Alphabet) -> bool {
  node.sequence[pos] == alphabet.gap()
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct LeafDowns<'a> {
  pub(crate) forward: &'a EdgeMap<SparseEdgeForward>,
  pub(crate) node_states: &'a NodeMap<SparseNodeState>,
}

impl<'a> LeafDowns<'a> {
  pub(crate) fn down(self, edge_key: GraphEdgeKey, parent_key: GraphNodeKey) -> LeafDown<'a> {
    LeafDown {
      down: &self.forward[&edge_key].msg_from_parent,
      parent: &self.node_states[&parent_key],
    }
  }
}

pub(crate) struct LeafDown<'a> {
  down: &'a SparseSeqDistribution,
  parent: &'a SparseNodeState,
}

impl LeafDown<'_> {
  pub(crate) fn posterior(&self, observed: AsciiChar, pos: usize, alphabet: &Alphabet) -> Option<Array1<f64>> {
    leaf_posterior(observed, pos, self.down, self.parent, alphabet)
  }
}

#[cfg_attr(
  dylint_lib = "custom",
  expect(
    error_dropped_by_pattern,
    reason = "a character without a profile in the alphabet has no posterior, so imputation keeps the observed character"
  )
)]
pub(crate) fn leaf_posterior(
  observed: AsciiChar,
  pos: usize,
  down: &SparseSeqDistribution,
  parent: &SparseNodeState,
  alphabet: &Alphabet,
) -> Option<Array1<f64>> {
  let from_parent = down
    .variable
    .get(pos)
    .or_else(|| parent.globally_missing.get(pos))
    .map(|var| var.dis)
    .or_else(|| {
      down
        .fixed_at(pos, explicit_or_reference_state(parent, pos, alphabet))
        .map(|fixed| fixed.dis.as_slice())
    })?;
  let Ok(mask) = alphabet.get_profile(observed) else {
    return None;
  };
  let mut posterior = &aview1(from_parent) * mask;
  let total = posterior.sum();
  if total > 0.0 && total.is_finite() {
    posterior /= total;
  }
  Some(posterior)
}

pub(crate) fn map_state(node: &SparseNodeState, pos: usize, alphabet: &Alphabet) -> AsciiChar {
  node
    .fixed_change(pos)
    .map_or_else(|| explicit_or_reference_state(node, pos, alphabet), Sub::qry)
}

fn explicit_or_reference_state(node: &SparseNodeState, pos: usize, alphabet: &Alphabet) -> AsciiChar {
  match node.profile.variable.get(pos) {
    Some(var) => alphabet.char(most_likely_state(&aview1(var.dis)).unwrap_or(0)),
    None => node
      .globally_missing
      .most_likely_state_at(pos)
      .or_else(|| node.sequence.get(pos).copied())
      .unwrap_or_else(|| alphabet.char(0)),
  }
}
