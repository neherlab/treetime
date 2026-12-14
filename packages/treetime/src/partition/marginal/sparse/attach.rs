//! Likelihood of a subtree attached to an edge of another tree, from the stored sparse messages.
//!
//! A sparse message lists explicit profiles at some sites and keys every other site to the Fitch sequence of the
//! node that owns it: an implicit site carries the fixed profile of the owner's state there, and the sites where
//! the owner's subtree has no data carry nothing. The marginal passes only combine messages of neighbouring nodes
//! and reconcile their keys edge by edge. Messages of nodes that are not neighbours, as an attachment of a pruned
//! subtree needs, must first be made explicit wherever their keys differ from the node whose sequence frames the
//! combination, and wherever one of them has no data. The positions where two keys can differ are the changes on
//! the path between their nodes (`fn edge_key_changes()`), so the combination costs the listed sites, not the
//! sequence length.

#![cfg_attr(
  not(test),
  expect(
    dead_code,
    reason = "the native tree search is the intended caller; until then only the tests use it"
  )
)]

use crate::alphabet::alphabet::Alphabet;
use crate::gtr::gtr::GTR;
use crate::hacks::fix_branch_length::fix_branch_length;
use crate::make_internal_report;
use crate::optimize::dispatch::optimal_branch_length;
use crate::partition::marginal::reconstruction::SparseReconstruction;
use crate::partition::marginal::sparse::backward::own_state;
use crate::partition::marginal::sparse::candidate_sites::{CandidateSiteEvents, CandidateSites, SiteSlot};
use crate::partition::marginal::sparse::message::{
  Factor, GroupInputs, GroupSpec, combine_messages, count_states, group_specs, normalize_1d_inplace,
};
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::optimize::contribution::OptimizationContribution;
use crate::partition::optimize::sparse::{GroupedSiteContributions, PartitionContribution};
use crate::partition::storage::sparse::{FixedProfiles, SparseNodeObs, SparseSeqDistribution};
use crate::partition::storage::var_pos_map::VarPosMap;
use crate::seq::mutation::Sub;
use eyre::Report;
use itertools::{Itertools, izip};
use ndarray::{Array1, Array2, ArrayView2};
use std::collections::BTreeMap;
use std::sync::Arc;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::node::GraphNodeKey;
use treetime_primitives::{AsciiChar, LogLh, Seq};
use treetime_utils::cast::ToF64Exact;
use treetime_utils::interval::range::range_contains;

/// A message at the point where it is combined, with the sequence of the node that keys its implicit sites, the
/// sorted positions outside of which that key equals the frame of the combination, and the sites where the message
/// carries no information
#[derive(Clone, Copy)]
pub(crate) struct KeyedMessage<'a> {
  pub(crate) message: &'a SparseSeqDistribution,
  pub(crate) key: &'a Arc<Seq>,
  pub(crate) changes: &'a [usize],
  pub(crate) no_data: &'a [(usize, usize)],
}

/// The messages of an insertion of a subtree into an edge, each where it meets the edge: the message from the rest
/// of the tree at the parent end, the message of the subtree below the edge at the child end, and the message of the
/// inserted subtree at its root. The child end frames the combination.
pub(crate) struct Insertion<'a> {
  /// The Fitch sequence of the edge's child end, which frames the combination
  pub(crate) frame: &'a Seq,
  pub(crate) outside: KeyedMessage<'a>,
  pub(crate) below: KeyedMessage<'a>,
  pub(crate) subtree: KeyedMessage<'a>,
}

/// Branch lengths of an attachment: the edge is split into `to_parent` and `to_child` at a new node, which the
/// subtree joins by a branch of length `to_subtree`
#[derive(Clone, Copy, Debug)]
pub(crate) struct AttachLengths {
  pub(crate) to_parent: f64,
  pub(crate) to_child: f64,
  pub(crate) to_subtree: f64,
}

/// Log-likelihood of an insertion into an edge whose child end is `frame`, at the lengths of `lengths`: the sum over
/// the partitions `parts` of the log-likelihood of each partition's messages `insertions`. The messages are
/// propagated from where they meet the edge to the new node, and combined there in the frame of the child end.
pub(crate) fn insertion_log_lh(
  parts: &[SparseReconstruction],
  frame: GraphNodeKey,
  insertions: &[Insertion<'_>],
  lengths: AttachLengths,
) -> Result<LogLh, Report> {
  izip!(parts, insertions)
    .map(|(part, insertion)| Ok(insertion_table(part, frame, insertion)?.log_lh(&insertion_matrices(part, lengths))))
    .sum()
}

/// Rounds of the coordinate ascent over the three lengths of an insertion
const INSERTION_ROUNDS: usize = 2;

/// The lengths of an insertion into an edge whose child end is `frame` that maximise its likelihood summed over the
/// partitions `parts`, whose messages are `insertions`, starting from `lengths`, and the log-likelihood there. Each
/// round optimises one length at a time, with the others held: in each partition, the messages of the other two arms,
/// propagated and combined at the new node, meet the message of the arm, and the length maximises the sum of the
/// partitions' edge likelihoods, as the branch-length step of `optimize` does.
pub(crate) fn optimize_insertion(
  parts: &[SparseReconstruction],
  frame: GraphNodeKey,
  insertions: &[Insertion<'_>],
  lengths: AttachLengths,
) -> Result<(AttachLengths, LogLh), Report> {
  let total_length = parts.iter().map(|part| part.partition.length).sum();
  let tables = izip!(parts, insertions)
    .map(|(part, insertion)| insertion_table(part, frame, insertion))
    .collect::<Result<Vec<_>, Report>>()?;
  let mut lengths = lengths;
  for _ in 0..INSERTION_ROUNDS {
    for arm in 0..3 {
      let contributions = izip!(parts, &tables)
        .map(|(part, table)| table.arm_contribution(&part.gtr, &insertion_matrices(part, lengths), arm))
        .collect_vec();
      let length = match arm {
        0 => &mut lengths.to_parent,
        1 => &mut lengths.to_child,
        _ => &mut lengths.to_subtree,
      };
      *length = optimal_branch_length(&contributions, *length, total_length)?;
    }
  }
  let log_lh = izip!(parts, &tables)
    .map(|(part, table)| table.log_lh(&insertion_matrices(part, lengths)))
    .sum();
  Ok((lengths, log_lh))
}

/// The site table of the three messages of `insertion`, in the frame of the edge's child end `frame`
fn insertion_table(
  reconstruction: &SparseReconstruction,
  frame: GraphNodeKey,
  insertion: &Insertion<'_>,
) -> Result<KeyedSiteTable, Report> {
  KeyedSiteTable::new(
    insertion.frame,
    &reconstruction.partition.obs_nodes[&frame],
    &[insertion.outside, insertion.below, insertion.subtree],
    &reconstruction.partition.alphabet,
  )
}

/// The matrices that propagate the profiles of an insertion's messages, as rows, to the new node by multiplication
/// from the right: down the edge from its parent end, and up from its child end and from the subtree
fn insertion_matrices(reconstruction: &SparseReconstruction, lengths: AttachLengths) -> [Array2<f64>; 3] {
  [
    propagator(reconstruction, lengths.to_parent).reversed_axes(),
    propagator(reconstruction, lengths.to_child),
    propagator(reconstruction, lengths.to_subtree),
  ]
}

/// The matrix $e^{Qt}$ of a branch of `length`, clamped as the marginal passes clamp it
pub(crate) fn propagator(reconstruction: &SparseReconstruction, length: f64) -> Array2<f64> {
  let length = fix_branch_length(reconstruction.partition.total_length, length);
  reconstruction.gtr.expQt(length)
}

/// The sites of keyed messages in a frame, as `fn combine_keyed()` takes them, as a table: a row per listed site and
/// per state of each group of unlisted sites, with the profile of every message there and the number of sites of
/// the row. With the messages' own log-likelihoods, it gives the likelihood of their combination, each message
/// propagated by any matrix, without combining the messages again.
pub(crate) struct KeyedSiteTable {
  /// A matrix of rows by states per message; ones where the message has no data
  profiles: Vec<Array2<f64>>,
  /// Whether each message has data at each row
  has_data: Vec<Vec<bool>>,
  counts: Vec<f64>,
  log_lh: LogLh,
}

/// The profiles of one message at the rows of a table, and where it has data
#[derive(Clone, Copy)]
pub(crate) struct TableColumn<'t> {
  profiles: ArrayView2<'t, f64>,
  has_data: &'t [bool],
}

impl KeyedSiteTable {
  pub(crate) fn new(
    frame: &Seq,
    frame_obs: &SparseNodeObs,
    messages: &[KeyedMessage<'_>],
    alphabet: &Alphabet,
  ) -> Result<Self, Report> {
    let n_states = alphabet.n_canonical();
    let sites = keyed_sites(frame, frame_obs, messages, alphabet)?;
    let mut flat = vec![Vec::with_capacity(sites.len() * n_states); messages.len()];
    let mut has_data = vec![Vec::with_capacity(sites.len()); messages.len()];
    let mut counts = Vec::with_capacity(sites.len());
    let mut push = |count: usize, profiles: &mut dyn Iterator<Item = Option<&[f64]>>| {
      for ((flat, has_data), profile) in flat.iter_mut().zip(&mut has_data).zip(profiles) {
        match profile {
          Some(profile) => flat.extend_from_slice(profile),
          None => flat.extend(std::iter::repeat_n(1.0, n_states)),
        }
        has_data.push(profile.is_some());
      }
      counts.push(count.to_f64_exact());
    };

    let mut remaining = alphabet
      .canonical()
      .map(|state| (state, frame_obs.composition.get(state).unwrap_or(0)))
      .collect::<BTreeMap<_, _>>();
    for (pos, state, references) in sites.iter() {
      if let Some(count) = remaining.get_mut(&state) {
        *count = count.saturating_sub(1);
      }
      push(
        1,
        &mut izip!(messages, references).map(|(keyed, &reference)| site_profile(*keyed, pos, state, reference)),
      );
    }
    let listed = sites.iter().map(|(pos, _, _)| pos).collect_vec();
    for spec in keyed_specs(frame_obs, messages) {
      let group_counts = count_states(alphabet, frame, &spec.ranges, &listed);
      for (state, &count) in alphabet.canonical().zip(&group_counts) {
        if let Some(total) = remaining.get_mut(&state) {
          *total = total.saturating_sub(count);
        }
        if count > 0 {
          push(
            count,
            &mut izip!(messages, &spec.factors).map(|(keyed, &factor)| {
              factor_fixed(keyed.message, factor)
                .and_then(|fixed| fixed.get(state))
                .map(|fixed| fixed.dis.as_slice())
            }),
          );
        }
      }
    }
    for (state, count) in remaining {
      if count > 0 {
        push(
          count,
          &mut messages
            .iter()
            .map(|keyed| keyed.message.fixed.get(state).map(|fixed| fixed.dis.as_slice())),
        );
      }
    }

    let rows = counts.len();
    let profiles = flat
      .into_iter()
      .map(|flat| Array2::from_shape_vec((rows, n_states), flat))
      .collect::<Result<Vec<_>, _>>()?;
    Ok(Self {
      profiles,
      has_data,
      counts,
      log_lh: messages.iter().map(|keyed| keyed.message.log_lh).sum(),
    })
  }

  /// The profiles of message `index`
  pub(crate) fn at(&self, index: usize) -> TableColumn<'_> {
    TableColumn {
      profiles: self.profiles[index].view(),
      has_data: &self.has_data[index],
    }
  }

  /// Product of the messages, each propagated by multiplying its profiles from the right by its matrix, leaving out
  /// message `skip`, and the rows where any of its factors has data
  fn product(&self, matrices: &[Array2<f64>], skip: Option<usize>) -> (Array2<f64>, Vec<bool>) {
    let rows = self.counts.len();
    let mut product = Array2::ones((rows, self.profiles.first().map_or(0, Array2::ncols)));
    let mut has_data = vec![false; rows];
    for (index, matrix) in matrices.iter().enumerate() {
      if Some(index) == skip {
        continue;
      }
      let mut propagated = self.profiles[index].dot(matrix);
      for (row, (&with_data, any)) in self.has_data[index].iter().zip(&mut has_data).enumerate() {
        if with_data {
          *any = true;
        } else {
          propagated.row_mut(row).fill(1.0);
        }
      }
      product *= &propagated;
    }
    (product, has_data)
  }

  /// Log-likelihood of the combination of the messages, each propagated by multiplying its profiles from the right
  /// by its matrix
  pub(crate) fn log_lh(&self, matrices: &[Array2<f64>]) -> LogLh {
    let (product, _) = self.product(matrices, None);
    let sites: f64 = izip!(product.rows(), &self.counts)
      .map(|(row, &count)| count * row.sum().ln())
      .sum();
    self.log_lh + LogLh::new(sites)
  }

  /// Site likelihoods of the arm `arm` of an insertion as a function of its length, with the other arms propagated
  /// by `matrices`: the product of the other two arms at the new node meets the arm's own message. The arm to the
  /// parent end (0) has the new node at its child end; the other two have it at their parent end.
  fn arm_contribution(&self, gtr: &GTR, matrices: &[Array2<f64>], arm: usize) -> OptimizationContribution {
    let (mut rest, has_data) = self.product(matrices, Some(arm));
    for mut row in rest.rows_mut() {
      normalize_1d_inplace(row.view_mut(), 1.0);
    }
    let rest = TableColumn {
      profiles: rest.view(),
      has_data: &has_data,
    };
    if arm == 0 {
      self.contribution(gtr, self.at(arm), rest)
    } else {
      self.contribution(gtr, rest, self.at(arm))
    }
  }

  /// Site likelihoods of an edge of variable length between `parent` at its parent end and `child` at its child
  /// end, rows of this table, as the branch-length optimisation takes them. Rows where either has no data are
  /// constant in the length and left out.
  pub(crate) fn contribution(
    &self,
    gtr: &GTR,
    parent: TableColumn<'_>,
    child: TableColumn<'_>,
  ) -> OptimizationContribution {
    let coefficients = child.profiles.dot(gtr.v()) * parent.profiles.dot(&gtr.v_inv().t());
    let mut contributions = GroupedSiteContributions::with_capacity(self.counts.len());
    for (row, &count, &parent_data, &child_data) in
      izip!(coefficients.rows(), &self.counts, parent.has_data, child.has_data)
    {
      if parent_data && child_data {
        contributions.add(count, row.to_owned());
      }
    }
    OptimizationContribution::Sparse(PartitionContribution::new(contributions.into_vec(), gtr))
  }
}

/// The profile of `keyed` at `pos`: its explicit one, or the fixed one of the state it reads; none where it has no
/// data
fn site_profile(keyed: KeyedMessage<'_>, pos: usize, state: AsciiChar, reference: Option<AsciiChar>) -> Option<&[f64]> {
  if let Some(variable) = keyed.message.variable.get(pos) {
    return Some(variable.dis);
  }
  keyed
    .message
    .fixed_at(pos, reference.unwrap_or(state))
    .map(|fixed| fixed.dis.as_slice())
}

/// The shared profiles a message gives the sites of a group: none where it has no data
fn factor_fixed(message: &SparseSeqDistribution, factor: Factor) -> Option<&FixedProfiles> {
  match factor {
    Factor::Group(index) => Some(&message.partial[index].fixed),
    Factor::Default => Some(&message.fixed),
    Factor::Missing => None,
  }
}

/// Positions where the Fitch sequences of the two ends of `edge` can differ: the substitutions and indels of the
/// edge and the sites where the child subtree has no data, which `fn parsimony_seq()` marks unknown. A leaf keeps
/// its Fitch sequence, whose ambiguous sites take a state of the parent's set. Sorted; the ends may agree at some of
/// them. Along a path, the union of these lists over its edges holds every position where the keys of its ends
/// differ.
pub(crate) fn edge_key_changes(
  partition: &PartitionMarginalSparse,
  graph: &Graph,
  edge: GraphEdgeKey,
) -> Result<Vec<usize>, Report> {
  let (_, child) = graph.edge_endpoints(edge)?;
  let edge_obs = partition
    .obs_edges
    .get(edge)
    .ok_or_else(|| make_internal_report!("Edge {edge} has no observation"))?;
  let child_obs = &partition.obs_nodes[&child];
  let ranges = edge_obs
    .indels
    .iter()
    .map(|indel| indel.range)
    .chain(child_obs.unknown.iter().copied());
  let mut changes = edge_obs
    .fitch_subs()
    .iter()
    .map(Sub::pos)
    .chain(ranges.flat_map(|(start, end)| start..end))
    .collect_vec();
  changes.sort_unstable();
  changes.dedup();
  Ok(changes)
}

/// Union of sorted position lists, such as the key changes of the edges of a path
pub(crate) fn merge_changes(lists: &[&[usize]]) -> Vec<usize> {
  lists.iter().map(|list| list.iter().copied()).kmerge().dedup().collect()
}

/// Message from the rest of the tree at the parent end of `edge`, valid at every site. `msg_to_child` of the
/// forward pass leaves out the sites where the child subtree has no data, because the child takes the parent's
/// posterior there; here those sites get that posterior, and the sites without data in the whole tree the
/// equilibrium frequencies of the root prior.
pub(crate) fn outside_message(
  reconstruction: &SparseReconstruction,
  graph: &Graph,
  edge: GraphEdgeKey,
  parent_sequence: &Seq,
) -> Result<SparseSeqDistribution, Report> {
  let (parent, _) = graph.edge_endpoints(edge)?;
  let forward = reconstruction
    .edges
    .forward
    .get(edge)
    .ok_or_else(|| make_internal_report!("Edge {edge} has no forward message"))?;
  let backward = &reconstruction.edges.backward[&edge];
  let parent = &reconstruction.node_states[&parent];
  let alphabet = &reconstruction.partition.alphabet;
  let mut fill = VarPosMap::default();
  for pos in backward.child_no_data.iter().flat_map(|&(start, end)| start..end) {
    if forward.msg_to_child.variable.contains_key(pos) {
      continue;
    }
    let state = parent_sequence[pos];
    if let Some(prior) = parent.globally_missing.get(pos) {
      fill.insert(pos, prior.state, prior.dis);
    } else if let Some(posterior) = parent.profile.variable.get(pos) {
      fill.insert(pos, posterior.state, posterior.dis);
    } else if let Some(posterior) = parent.outside_at(pos, state) {
      fill.insert(pos, state, posterior);
    } else if let Some(fixed) = alphabet
      .is_canonical(state)
      .then(|| parent.profile.fixed_at(pos, state))
      .flatten()
    {
      fill.insert(pos, state, &fixed.dis);
    }
  }
  let mut message = forward.msg_to_child.clone();
  message.variable.merge(fill);
  Ok(message)
}

/// Product of messages that different nodes key, at a point framed by `frame` (the Fitch sequence of a node,
/// with its observation `frame_obs`). A site is implicit only where every message keys it to the frame's state
/// and has data; every other site is listed: where a message's key differs from the frame, its fixed profile of
/// its own key applies, and where it has no data it contributes nothing. A message's key must equal the frame
/// outside of its `changes`. At the root, `prior` holds the equilibrium frequencies.
pub(crate) fn combine_keyed(
  frame: &Seq,
  frame_obs: &SparseNodeObs,
  messages: &[KeyedMessage<'_>],
  prior: Option<&Array1<f64>>,
  alphabet: &Alphabet,
) -> Result<SparseSeqDistribution, Report> {
  let sites = keyed_sites(frame, frame_obs, messages, alphabet)?;
  let distributions = messages.iter().map(|keyed| keyed.message).collect::<Vec<_>>();
  let specs = keyed_specs(frame_obs, messages);
  combine_messages(
    &frame_obs.composition,
    &distributions,
    &sites,
    alphabet,
    prior,
    Some(GroupInputs {
      sequence: frame,
      specs: &specs,
    }),
  )
}

/// The groups of unlisted sites of keyed messages: where a message has no data, or where it has a partial group
fn keyed_specs(frame_obs: &SparseNodeObs, messages: &[KeyedMessage<'_>]) -> Vec<GroupSpec> {
  let distributions = messages.iter().map(|keyed| keyed.message).collect::<Vec<_>>();
  let missing = messages.iter().map(|keyed| keyed.no_data).collect::<Vec<_>>();
  group_specs(
    &distributions,
    &missing,
    &vec![false; messages.len()],
    &frame_obs.non_char,
  )
}

/// The sites that `fn combine_keyed()` lists, with the state each message reads there
fn keyed_sites(
  frame: &Seq,
  frame_obs: &SparseNodeObs,
  messages: &[KeyedMessage<'_>],
  alphabet: &Alphabet,
) -> Result<CandidateSites, Report> {
  let mut events = CandidateSiteEvents::with_capacity(messages.len(), 0);
  for &(start, end) in &frame_obs.non_char {
    for pos in start..end {
      events.or_insert(pos, SiteSlot::State, alphabet.gap());
    }
  }
  for keyed in messages {
    if keyed.key.len() != frame.len() {
      return Err(make_internal_report!(
        "A message keyed by a sequence of length {} meets a frame of length {}",
        keyed.key.len(),
        frame.len()
      ));
    }
    for (&pos, profile) in &keyed.message.variable {
      events.or_insert(pos, SiteSlot::State, profile.state);
    }
    for &pos in keyed.changes {
      if keyed.key[pos] != frame[pos] {
        events.or_insert(pos, SiteSlot::State, frame[pos]);
      }
    }
  }
  let mut sites = events.finish();
  sites.relabel(|pos, state| {
    let own = if alphabet.is_canonical(frame[pos]) {
      frame[pos]
    } else {
      state
    };
    own_state(alphabet, frame_obs, pos, own)
  });
  sites.fill_missing_references(|index, pos, _| {
    if range_contains(messages[index].no_data, pos) {
      alphabet.unknown()
    } else {
      messages[index].key[pos]
    }
  });
  Ok(sites)
}
