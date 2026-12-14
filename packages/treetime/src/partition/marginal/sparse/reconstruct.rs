use crate::alphabet::alphabet::Alphabet;
use crate::partition::marginal::posterior_states::{AmbiguityThreshold, most_likely_state};
use crate::partition::marginal::sample::{Resolve, resolve_profile};
use crate::partition::marginal::sparse::globally_missing::SitePosterior;
use crate::partition::storage::sparse::{
  SparseEdgeForward, SparseEdgeObs, SparseNodeObs, SparseNodeState, SparseSeqDistribution,
};
use crate::seq::overlay::SeqOverlay;
use crate::seq::sink::AmbiguousSites;
use ndarray::{Array1, aview1};
use std::collections::BTreeMap;
use std::sync::Arc;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::node::GraphNodeKey;
use treetime_primitives::{AsciiChar, Seq};
use treetime_utils::interval::range_difference::range_difference;

/// The Fitch sequence of a node from that of its parent `seq`: the substitutions and then the indels of its edge
/// applied, and its unknown sites outside its gaps set to unknown
pub(crate) fn parsimony_seq(seq: Seq, edge_obs: &SparseEdgeObs, node_obs: &SparseNodeObs, alphabet: &Alphabet) -> Seq {
  mark_unknown(apply_edge_events(seq, edge_obs, alphabet), node_obs, alphabet)
}

/// The sequence `seq` of a node with its unknown sites outside its gaps set to unknown: for an internal node, the sites
/// where none of its children has data, as the marginal passes read them
pub(crate) fn mark_unknown(mut seq: Seq, node_obs: &SparseNodeObs, alphabet: &Alphabet) -> Seq {
  for r in range_difference(&node_obs.unknown, &node_obs.gaps) {
    seq[r.0..r.1].fill(alphabet.unknown());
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

/// The most likely sequence of an internal node whose Fitch sequence is `sequence`
pub(crate) fn map_seq(node: &SparseNodeState, sequence: &Seq, alphabet: &Alphabet) -> Seq {
  map_seq_sampled(node, sequence, alphabet, &mut Resolve::Argmax)
}

pub(crate) fn map_seq_overlay(node: &SparseNodeState, sequence: &Arc<Seq>, alphabet: &Alphabet) -> SeqOverlay {
  let overrides = variable_states(node, sequence, alphabet, &mut Resolve::Argmax).collect();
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
  } else {
    for (pos, state) in variable_states(node, sequence, alphabet, resolve) {
      seq[pos] = state;
    }
  }

  if matches!(resolve, Resolve::Sample(_)) {
    for pos in 0..seq.len() {
      if node.has_posterior_at(pos, sequence[pos]) {
        continue;
      }
      if let Some(fixed) = node.profile.fixed.get(seq[pos]) {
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
  let fixed_codes: BTreeMap<AsciiChar, AsciiChar> = node
    .profile
    .fixed
    .iter()
    .filter_map(|fixed| {
      threshold
        .ambiguity_char(&aview1(&fixed.dis), alphabet)
        .map(|code| (fixed.state, code))
    })
    .collect();
  if !fixed_codes.is_empty() {
    let fixed_sites = sequence
      .iter()
      .enumerate()
      .filter(|&(pos, &state)| !node.has_posterior_at(pos, state))
      .filter_map(|(pos, state)| fixed_codes.get(state).map(|&code| (pos, code)));
    sites.extend(fixed_sites);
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

/// The messages from the parents of the leaves, from which a leaf's missing sites are imputed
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

/// The message from the parent of a leaf, the leaf's posteriors where it has no data, and the parent's state and Fitch
/// sequence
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
    .map(|var| var.dis)
    .or_else(|| leaf.outside_at(pos, *parent_sequence.get(pos)?))
    .or_else(|| {
      down
        .fixed
        .get(map_state(parent, pos, alphabet, || parent_sequence.get(pos).copied()))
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

/// The most likely state of `node` at `pos`, or its own state there, which `sequence` gives, where it has no posterior
pub(crate) fn map_state(
  node: &SparseNodeState,
  pos: usize,
  alphabet: &Alphabet,
  sequence: impl FnOnce() -> Option<AsciiChar>,
) -> AsciiChar {
  let most_likely = |dis: &[f64]| alphabet.char(most_likely_state(&aview1(dis)).unwrap_or(0));
  match node.profile.variable.get(pos) {
    Some(var) => most_likely(var.dis),
    None => node
      .globally_missing
      .most_likely_state_at(pos)
      .or_else(|| {
        let state = sequence()?;
        Some(node.outside_at(pos, state).map_or(state, most_likely))
      })
      .unwrap_or_else(|| alphabet.char(0)),
  }
}
