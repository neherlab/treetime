use crate::alphabet::alphabet::Alphabet;
use crate::partition::history::EdgeEdits;
use crate::partition::marginal::posterior_states::AmbiguityThreshold;
use crate::partition::marginal::sample::{Resolve, resolve_profile};
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::marginal::sparse::path_states::NodeSeq;
use crate::partition::storage::sparse::{
  FixedProfiles, SparseEdgeForward, SparseEdgeObs, SparseNodeObs, SparseNodeState,
};
use crate::seq::mutation::Sub;
use crate::seq::overlay::SeqOverlay;
use crate::seq::sink::AmbiguousSites;
use eyre::Report;
use itertools::Itertools;
use ndarray::{Array1, Array2, aview1};
use std::collections::BTreeMap;
use std::sync::Arc;
use treetime_primitives::{AsciiChar, Seq};

pub(crate) fn parsimony_seq(seq: Seq, edge_obs: &SparseEdgeObs, node_obs: &SparseNodeObs, alphabet: &Alphabet) -> Seq {
  mark_unknown(apply_edge_events(seq, edge_obs, alphabet), node_obs, alphabet)
}

pub(crate) fn mark_unknown(mut seq: Seq, node_obs: &SparseNodeObs, alphabet: &Alphabet) -> Seq {
  for &(start, end) in &node_obs.unknown {
    seq[start..end].fill(alphabet.unknown());
  }
  seq
}

pub(crate) fn apply_edge_events(mut seq: Seq, edge_obs: &SparseEdgeObs, alphabet: &Alphabet) -> Seq {
  EdgeEdits::fitch(edge_obs, alphabet).apply(&mut seq);
  seq
}

/// A fixed profile shares a reference label, which need not be its mode.
/// The usual identity mapping needs no traversal of the underlying sequence.
pub(crate) fn fixed_map_changes(
  node: &SparseNodeState,
  sequence: &dyn NodeSeq,
  partition: &PartitionMarginalSparse,
) -> Result<Vec<Sub>, Report> {
  let alphabet = &partition.alphabet;
  let changes = |profiles: &FixedProfiles| profiles.iter().any(|p| p.count > 0 && p.mode(alphabet) != p.state);
  let ranges = if changes(&node.profile.fixed) {
    vec![(0, partition.length)]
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
  let mut result = vec![];
  if !ranges.is_empty() {
    sequence.for_each_state(&ranges, &mut |pos, state| {
      if alphabet.is_canonical(state)
        && node.own_posterior_at(pos, state).is_none()
        && let Some(fixed) = node.profile.fixed_at(pos, state)
        && fixed.mode(alphabet) != state
      {
        result.push(Sub::new(state, pos, fixed.mode(alphabet)));
      }
    });
  }
  result.into_iter().collect()
}

pub(crate) fn map_seq(node: &SparseNodeState, sequence: &Seq, alphabet: &Alphabet) -> Seq {
  map_seq_sampled(node, sequence, alphabet, &mut Resolve::Argmax)
}

pub(crate) fn map_seq_overlay(node: &SparseNodeState, sequence: &Arc<Seq>, alphabet: &Alphabet) -> SeqOverlay {
  let overrides = variable_states(node, sequence, alphabet, &mut Resolve::Argmax)
    .merge_by(node.map_changes.iter().map(|s| (s.pos(), s.qry())), |a, b| a.0 < b.0)
    .collect();
  SeqOverlay::new(Arc::clone(sequence), overrides)
}

pub(crate) fn map_seq_sampled(
  node: &SparseNodeState,
  sequence: &Seq,
  alphabet: &Alphabet,
  resolve: &mut Resolve,
) -> Seq {
  let mut seq = sequence.clone();

  for (pos, state) in variable_states(node, sequence, alphabet, resolve) {
    seq[pos] = state;
  }

  if matches!(resolve, Resolve::Argmax) {
    for change in &node.map_changes {
      seq[change.pos()] = change.qry();
    }
  } else {
    for pos in 0..seq.len() {
      let state = sequence[pos];
      if node.own_posterior_at(pos, state).is_some() {
        continue;
      }
      if let Some(fixed) = node.profile.fixed_at(pos, state) {
        seq[pos] = alphabet.char(resolve_profile(aview1(&fixed.dis), resolve));
      }
    }
  }

  seq
}

fn variable_states<'a>(
  node: &'a SparseNodeState,
  sequence: &'a Seq,
  alphabet: &'a Alphabet,
  resolve: &'a mut Resolve<'_>,
) -> impl Iterator<Item = (usize, AsciiChar)> + 'a {
  node
    .posteriors(sequence)
    .filter(|&(pos, _)| sequence[pos] != alphabet.gap())
    .map(move |(pos, posterior)| (pos, alphabet.char(resolve_profile(aview1(posterior.dis), resolve))))
}

pub(crate) fn internal_ambiguity(
  node: &SparseNodeState,
  sequence: &Seq,
  alphabet: &Alphabet,
  threshold: AmbiguityThreshold,
) -> AmbiguousSites {
  let mut sites: AmbiguousSites = node
    .posteriors(sequence)
    .filter(|&(pos, _)| sequence[pos] != alphabet.gap())
    .filter_map(|(pos, posterior)| {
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
  let default_codes = codes(&node.profile.fixed);
  let group_codes = node
    .profile
    .partial
    .iter()
    .map(|group| codes(&group.fixed))
    .collect_vec();
  if !default_codes.is_empty() || group_codes.iter().any(|codes| !codes.is_empty()) {
    let shared_sites = sequence
      .iter()
      .enumerate()
      .filter(|&(pos, &state)| node.own_posterior_at(pos, state).is_none())
      .filter_map(|(pos, state)| {
        let codes = node
          .profile
          .group_at(pos)
          .map_or(&default_codes, |group| &group_codes[group]);
        codes.get(state).map(|&code| (pos, code))
      });
    sites.extend(shared_sites);
  }
  sites
}

/// Only needed for explicit posterior queries. At unknown sites the subtree
/// contributes no evidence, so propagate the parent's posterior directly.
pub(crate) struct LeafPosterior<'a> {
  pub(crate) edge: &'a SparseEdgeForward,
  pub(crate) parent: &'a SparseNodeState,
  pub(crate) parent_sequence: &'a Seq,
  pub(crate) transition: Array2<f64>,
  pub(crate) alphabet: &'a Alphabet,
}

impl LeafPosterior<'_> {
  pub(crate) fn at(&self, observed: AsciiChar, pos: usize) -> Option<Array1<f64>> {
    let state = self.parent_sequence[pos];
    let message = &self.edge.msg_to_child;
    let distribution = if observed == self.alphabet.unknown() {
      self.parent.posterior_at(pos, state)?.dis
    } else {
      message
        .variable
        .get(pos)
        .map(|v| v.dis)
        .or_else(|| message.fixed_at(pos, state).map(|fixed| fixed.dis.as_slice()))?
    };
    let mut posterior = self.transition.dot(&aview1(distribution));
    posterior *= self.alphabet.get_profile(observed).ok()?;
    let total = posterior.sum();
    if total > 0.0 && total.is_finite() {
      posterior /= total;
    }
    Some(posterior)
  }

  pub(crate) fn ambiguity(&self, obs: &SparseNodeObs, threshold: AmbiguityThreshold) -> AmbiguousSites {
    let unknown = obs
      .unknown
      .iter()
      .flat_map(|&(start, end)| start..end)
      .map(|pos| (pos, self.alphabet.unknown()));
    let ambiguous = obs
      .fitch
      .variable
      .iter()
      .map(|(&pos, &set)| (pos, self.alphabet.set_to_char(set)));
    unknown
      .chain(ambiguous)
      .filter_map(|(pos, observed)| {
        let posterior = self.at(observed, pos)?;
        threshold
          .ambiguity_char(&posterior, self.alphabet)
          .map(|code| (pos, code))
      })
      .collect()
  }
}
