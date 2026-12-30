use crate::alphabet::alphabet::Alphabet;
use crate::partition::history::{DeletedStates, EdgeEdits};
use crate::partition::marginal::posterior_states::AmbiguityThreshold;
use crate::partition::marginal::sample::{Resolve, resolve_profile};
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::marginal::sparse::path_states::NodeSeq;
use crate::partition::storage::sparse::{
  NodePosterior, SharedProfiles, SparseEdgeForward, SparseEdgeObs, SparseNodeObs, SparseNodeState,
};
use crate::seq::mutation::Sub;
use crate::seq::sink::AmbiguousSites;
use eyre::Report;
use itertools::Itertools;
use ndarray::{Array1, Array2, aview1};
use std::collections::BTreeMap;
use treetime_primitives::{AsciiChar, Seq};
use treetime_utils::interval::range::range_contains;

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

pub(crate) fn shared_map_changes(
  node: &SparseNodeState,
  sequence: &dyn NodeSeq,
  partition: &PartitionMarginalSparse,
) -> Result<Vec<Sub>, Report> {
  let alphabet = &partition.alphabet;
  let changes = |profiles: &SharedProfiles| profiles.iter().any(|p| p.mode(alphabet) != p.state);
  let ranges = if changes(&node.profile.shared.default) {
    vec![(0, partition.length)]
  } else {
    let changed: Vec<bool> = node
      .profile
      .shared
      .ranged
      .profiles()
      .iter()
      .map(changes)
      .collect();
    node
      .profile
      .shared
      .ranged
      .spans()
      .iter()
      .filter(|&&(_, _, id)| changed[id])
      .map(|&(start, end, _)| (start, end))
      .collect_vec()
  };
  let mut result = vec![];
  if !ranges.is_empty() {
    sequence.for_each_state(&ranges, &mut |pos, state| {
      if alphabet.is_canonical(state)
        && !node.profile.variable.contains_key(pos)
        && let Some(fixed) = node.profile.shared_at(pos, state)
        && fixed.mode(alphabet) != state
      {
        result.push(Sub::new(state, pos, fixed.mode(alphabet)));
      }
    });
  }
  result.into_iter().collect()
}

pub(crate) fn map_seq(node: &NodePosterior<'_>, sequence: &Seq, alphabet: &Alphabet) -> Seq {
  map_seq_sampled(node, sequence, alphabet, &mut Resolve::Argmax)
}

pub(crate) fn map_seq_sampled(
  node: &NodePosterior<'_>,
  sequence: &Seq,
  alphabet: &Alphabet,
  resolve: &mut Resolve,
) -> Seq {
  let mut seq = sequence.clone();

  for (pos, state) in variable_states(node, sequence, alphabet, resolve) {
    seq[pos] = state;
  }
  if matches!(resolve, Resolve::Argmax) {
    for change in &node.node.map_changes {
      seq[change.pos()] = change.qry();
    }
  } else {
    for pos in 0..seq.len() {
      let state = sequence[pos];
      if node.own_posterior_at(pos, state).is_some() {
        continue;
      }
      if let Some(fixed) = node.node.profile.shared_at(pos, state) {
        seq[pos] = alphabet.char(resolve_profile(aview1(&fixed.dis), resolve));
      }
    }
  }

  seq
}

fn variable_states<'a>(
  node: &'a NodePosterior<'a>,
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
  node: &NodePosterior<'_>,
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
  let codes = |profiles: &SharedProfiles| -> BTreeMap<AsciiChar, AsciiChar> {
    profiles
      .iter()
      .filter_map(|fixed| {
        threshold
          .ambiguity_char(&aview1(&fixed.dis), alphabet)
          .map(|code| (fixed.state, code))
      })
      .collect()
  };
  let default_codes = codes(&node.node.profile.shared.default);
  let group_codes = node
    .node
    .profile
    .shared
    .ranged
    .profiles()
    .iter()
    .map(codes)
    .collect_vec();
  if !default_codes.is_empty() || group_codes.iter().any(|codes| !codes.is_empty()) {
    let shared_sites = sequence
      .iter()
      .enumerate()
      .filter(|&(pos, &state)| node.own_posterior_at(pos, state).is_none())
      .filter_map(|(pos, state)| {
        let codes = node
          .node
          .profile
          .shared
          .ranged
          .index_at(pos)
          .map_or(&default_codes, |group| &group_codes[group]);
        codes.get(state).map(|&code| (pos, code))
      });
    sites.extend(shared_sites);
  }
  sites
}

pub(crate) fn root_tip_ambiguity(
  node: &NodePosterior<'_>,
  obs: &SparseNodeObs,
  sequence: &Seq,
  alphabet: &Alphabet,
  threshold: AmbiguityThreshold,
) -> AmbiguousSites {
  obs
    .ranges
    .unknown
    .iter()
    .flat_map(|&(start, end)| start..end)
    .chain(obs.fitch.ambiguous_calls(alphabet).map(|(pos, _)| pos))
    .filter_map(|pos| {
      let posterior = node.posterior_at(pos, sequence[pos])?;
      threshold
        .ambiguity_char(&aview1(posterior.dis), alphabet)
        .map(|code| (pos, code))
    })
    .collect()
}

pub(crate) struct LeafPosterior<'a> {
  pub(crate) edge: &'a SparseEdgeForward,
  pub(crate) pi: &'a Array1<f64>,
  pub(crate) parent_states: DeletedStates,
  pub(crate) parent_keys: Seq,
  pub(crate) unobserved: &'a [(usize, usize)],
  pub(crate) transition: Array2<f64>,
  pub(crate) alphabet: &'a Alphabet,
}

impl LeafPosterior<'_> {
  /// The posterior at an observed site of a leaf: the message from the parent propagated along the edge, times the
  /// prior and the observation.
  pub(crate) fn at(&self, observed: AsciiChar, pos: usize) -> Option<Array1<f64>> {
    let state = self.parent_keys[pos];
    let message = &self.edge.msg_to_child;
    let distribution = message
      .variable
      .get(pos)
      .map(|v| v.dis)
      .or_else(|| message.shared_at(pos, state).map(|fixed| fixed.dis.as_slice()))?;
    let mut posterior = self.transition.t().dot(&aview1(distribution));
    posterior *= self.pi;
    posterior *= self.alphabet.profile(observed)?;
    let total = posterior.sum();
    if total > 0.0 && total.is_finite() {
      posterior /= total;
    }
    Some(posterior)
  }

  pub(crate) fn ambiguity(&self, obs: &SparseNodeObs, threshold: AmbiguityThreshold) -> AmbiguousSites {
    let unknown = obs
      .ranges
      .unknown
      .iter()
      .flat_map(|&(start, end)| start..end)
      .filter(|&pos| !self.inherits_gap(pos))
      .map(|pos| (pos, self.alphabet.unknown()));
    unknown
      .chain(obs.fitch.ambiguous_calls(self.alphabet))
      .filter_map(|(pos, observed)| {
        let posterior = self.at(observed, pos)?;
        threshold
          .ambiguity_char(&posterior, self.alphabet)
          .map(|code| (pos, code))
      })
      .collect()
  }

  fn inherits_gap(&self, pos: usize) -> bool {
    range_contains(&self.parent_states.deleted, pos)
      || (self.alphabet.is_gap(self.parent_states.states[pos]) && !range_contains(self.unobserved, pos))
  }
}
