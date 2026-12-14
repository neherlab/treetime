use crate::alphabet::alphabet::Alphabet;
use crate::partition::marginal::posterior_states::{AmbiguityThreshold, most_likely_state};
use crate::partition::marginal::sample::{Resolve, resolve_profile};
use crate::partition::marginal::sparse::globally_missing::SitePosterior;
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::marginal::sparse::path_states::NodeSeq;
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

/// The Fitch sequence of a node from that of its parent `seq`: the substitutions and then the indels of its edge
/// applied, and its unknown sites set to unknown
pub(crate) fn parsimony_seq(seq: Seq, edge_obs: &SparseEdgeObs, node_obs: &SparseNodeObs, alphabet: &Alphabet) -> Seq {
  mark_unknown(apply_edge_events(seq, edge_obs, alphabet), node_obs, alphabet)
}

/// The sequence `seq` of a node with every site where it has no data set to unknown, also over its gaps: the
/// observation of a leaf, and the sequence of an internal node as the Fitch pass counts it and the marginal passes read it
pub(crate) fn mark_unknown(mut seq: Seq, node_obs: &SparseNodeObs, alphabet: &Alphabet) -> Seq {
  for &(start, end) in &node_obs.unknown {
    seq[start..end].fill(alphabet.unknown());
  }
  seq
}

/// The sequence of the child of an edge from that of its parent `seq`: the substitutions and then the indels of the
/// edge applied
pub(crate) fn apply_edge_events(mut seq: Seq, edge_obs: &SparseEdgeObs, alphabet: &Alphabet) -> Seq {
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
  seq
}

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

  if matches!(resolve, Resolve::Argmax) {
    node.globally_missing.write_most_likely(&mut seq, alphabet.gap());
    for (pos, state) in explicit_states(node, sequence, alphabet, resolve) {
      seq[pos] = state;
    }
    for change in &node.map_changes {
      seq[change.pos()] = change.qry();
    }
  } else {
    for (pos, state) in variable_states(node, sequence, alphabet, resolve) {
      seq[pos] = state;
    }
  }

  if matches!(resolve, Resolve::Sample(_)) {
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
  sequence: &'a Seq,
  alphabet: &'a Alphabet,
  resolve: &'a mut Resolve<'_>,
) -> impl Iterator<Item = (usize, AsciiChar)> + 'a {
  node
    .posteriors(sequence)
    .filter(|&(pos, _)| sequence[pos] != alphabet.gap())
    .filter_map(move |(pos, posterior)| match posterior {
      SitePosterior::Explicit(var) => Some((pos, alphabet.char(resolve_profile(aview1(var.dis), resolve)))),
      SitePosterior::Equilibrium => None,
    })
}

/// The sequence of a leaf whose Fitch sequence is `sequence`, with its ambiguous sites and, if `impute`, its missing
/// sites imputed from the message of its parent
pub(crate) fn reconstruct_leaf_sequence(
  sequence: &Seq,
  node_obs: &SparseNodeObs,
  down: Option<&LeafDown<'_>>,
  impute: bool,
  alphabet: &Alphabet,
) -> Seq {
  let mut seq = sequence.clone();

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
  sequence: &Seq,
  alphabet: &Alphabet,
  threshold: AmbiguityThreshold,
) -> AmbiguousSites {
  let equilibrium_code = threshold.ambiguity_char(&aview1(node.globally_missing.profile()), alphabet);
  let mut sites: AmbiguousSites = node
    .posteriors(sequence)
    .filter(|&(pos, _)| sequence[pos] != alphabet.gap())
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

pub(crate) fn leaf_ambiguity(
  sequence: &Seq,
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
        .map_or(sequence[pos], |&states| alphabet.set_to_char(states));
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

#[derive(Clone, Copy, Debug)]
pub(crate) struct LeafDowns<'a> {
  pub(crate) forward: &'a EdgeMap<SparseEdgeForward>,
  pub(crate) node_states: &'a NodeMap<SparseNodeState>,
}

impl<'a> LeafDowns<'a> {
  /// The message down `edge_key` from its parent `parent_key`, whose Fitch sequence is `parent_sequence`
  pub(crate) fn down<'s>(
    self,
    (edge_key, leaf_key): (GraphEdgeKey, GraphNodeKey),
    parent_key: GraphNodeKey,
    parent_sequence: &'s Seq,
  ) -> LeafDown<'s>
  where
    'a: 's,
  {
    LeafDown {
      down: &self.forward[&edge_key].msg_from_parent,
      leaf: &self.node_states[&leaf_key],
      parent: &self.node_states[&parent_key],
      parent_sequence,
    }
  }
}

pub(crate) struct LeafDown<'a> {
  down: &'a SparseSeqDistribution,
  leaf: &'a SparseNodeState,
  parent: &'a SparseNodeState,
  parent_sequence: &'a Seq,
}

impl LeafDown<'_> {
  pub(crate) fn posterior(&self, observed: AsciiChar, pos: usize, alphabet: &Alphabet) -> Option<Array1<f64>> {
    leaf_posterior(
      observed,
      pos,
      (self.down, self.leaf),
      (self.parent, self.parent_sequence),
      alphabet,
    )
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
  (down, leaf): (&SparseSeqDistribution, &SparseNodeState),
  (parent, parent_sequence): (&SparseNodeState, &Seq),
  alphabet: &Alphabet,
) -> Option<Array1<f64>> {
  let from_parent = down
    .variable
    .get(pos)
    .or_else(|| parent.globally_missing.get(pos))
    .or_else(|| leaf.outside_at(pos, *parent_sequence.get(pos)?))
    .map(|var| var.dis)
    .or_else(|| {
      let label = *parent_sequence.get(pos)?;
      let state = parent
        .fixed_change(pos)
        .map_or_else(|| parent.map_state(pos, label, alphabet), |_| label);
      down.fixed_at(pos, state).map(|fixed| fixed.dis.as_slice())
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
