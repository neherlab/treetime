use crate::alphabet::alphabet::Alphabet;
use crate::gtr::gtr::GTR;
use crate::hacks::fix_branch_length::fix_branch_length;
use crate::make_internal_report;
use crate::optimize::dispatch::optimal_branch_length;
use crate::partition::marginal::reconstruction::SparseReconstruction;
use crate::partition::marginal::sparse::candidate_sites::{CandidateSiteEvents, CandidateSites, SiteSlot};
use crate::partition::marginal::sparse::forward::outside_groups;
use crate::partition::marginal::sparse::message::{
  Factor, GroupInputs, GroupSpec, combine_messages, group_specs, normalize_1d_inplace,
};
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::marginal::sparse::path_states::NodeSeq;
use crate::partition::optimize::contribution::OptimizationContribution;
use crate::partition::optimize::sparse::{GroupedSiteContributions, PartitionContribution};
use crate::partition::storage::sparse::{FixedProfiles, PartialGroup, SparseNodeObs, SparseSeqDistribution};
use crate::partition::storage::var_pos_map::VarPosMap;
use crate::seq::composition::Composition;
use eyre::Report;
use itertools::{EitherOrBoth, Itertools, izip};
use ndarray::{Array1, Array2, ArrayView2};
use std::collections::BTreeMap;
use std::ops::Range;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::node::GraphNodeKey;
use treetime_primitives::{AsciiChar, LogLh};
use treetime_utils::cast::ToF64Exact;
use treetime_utils::interval::range::range_contains;
use treetime_utils::interval::range_difference::range_difference;
use treetime_utils::interval::range_union::range_union;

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

const INSERTION_ROUNDS: usize = 2;

pub(crate) fn optimize_insertion(
  parts: &[SparseReconstruction],
  frame: GraphNodeKey,
  insertions: &[Insertion<'_>],
  lengths: AttachLengths,
  arms: Range<usize>,
) -> Result<(AttachLengths, LogLh), Report> {
  let total_length = parts.iter().map(|part| part.partition.length).sum();
  let tables = izip!(parts, insertions)
    .map(|(part, insertion)| insertion_table(part, frame, insertion))
    .collect::<Result<Vec<_>, Report>>()?;
  let mut lengths = lengths;
  for _ in 0..INSERTION_ROUNDS {
    for arm in arms.clone() {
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

pub(crate) struct Insertion<'a> {
  pub(crate) frame: &'a dyn NodeSeq,
  pub(crate) outside: KeyedMessage<'a>,
  pub(crate) below: KeyedMessage<'a>,
  pub(crate) subtree: KeyedMessage<'a>,
}

fn insertion_matrices(reconstruction: &SparseReconstruction, lengths: AttachLengths) -> [Array2<f64>; 3] {
  [
    propagator(reconstruction, lengths.to_parent).reversed_axes(),
    propagator(reconstruction, lengths.to_child),
    propagator(reconstruction, lengths.to_subtree),
  ]
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct AttachLengths {
  pub(crate) to_parent: f64,
  pub(crate) to_child: f64,
  pub(crate) to_subtree: f64,
}

pub(crate) fn propagator(reconstruction: &SparseReconstruction, length: f64) -> Array2<f64> {
  let length = fix_branch_length(reconstruction.partition.total_length, length);
  reconstruction.gtr.expQt(length)
}

pub(crate) struct KeyedSiteTable {
  profiles: Vec<Array2<f64>>,
  has_data: Vec<Vec<bool>>,
  counts: Vec<f64>,
  log_lh: LogLh,
}

impl KeyedSiteTable {
  pub(crate) fn new(
    frame: &dyn NodeSeq,
    frame_obs: &SparseNodeObs,
    messages: &[KeyedMessage<'_>],
    alphabet: &Alphabet,
  ) -> Result<Self, Report> {
    let n_states = alphabet.n_canonical();
    let frame = Frame::new(frame, frame_obs, alphabet)?;
    let sites = keyed_sites(&frame, messages, alphabet)?;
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
      .map(|state| (state, frame.composition.get(state).unwrap_or(0)))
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
    for spec in keyed_specs(&frame, messages) {
      let group_counts = frame.sequence.count_states(alphabet, &spec.ranges, &listed);
      for (state, &count) in alphabet.canonical().zip(&group_counts) {
        if let Some(total) = remaining.get_mut(&state) {
          *total = total.saturating_sub(count);
        }
        if count > 0 {
          push(
            count,
            &mut izip!(messages, spec.factors_of(messages.len())).map(|(keyed, factor)| {
              fixed_profiles(keyed.message, factor)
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

  pub(crate) fn at(&self, index: usize) -> TableColumn<'_> {
    TableColumn {
      profiles: self.profiles[index].view(),
      has_data: &self.has_data[index],
    }
  }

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

  pub(crate) fn log_lh(&self, matrices: &[Array2<f64>]) -> LogLh {
    let (product, _) = self.product(matrices, None);
    let sites: f64 = izip!(product.rows(), &self.counts)
      .map(|(row, &count)| count * row.sum().ln())
      .sum();
    self.log_lh + LogLh::new(sites)
  }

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

#[derive(Clone, Copy)]
pub(crate) struct TableColumn<'t> {
  profiles: ArrayView2<'t, f64>,
  has_data: &'t [bool],
}

fn site_profile(keyed: KeyedMessage<'_>, pos: usize, state: AsciiChar, reference: Option<AsciiChar>) -> Option<&[f64]> {
  if let Some(variable) = keyed.message.variable.get(pos) {
    return Some(variable.dis);
  }
  keyed
    .message
    .fixed_at(pos, reference.unwrap_or(state))
    .map(|fixed| fixed.dis.as_slice())
}

fn fixed_profiles(message: &SparseSeqDistribution, factor: Factor) -> Option<&FixedProfiles> {
  match factor {
    Factor::Group(index) => Some(&message.partial[index].fixed),
    Factor::Default => Some(&message.fixed),
    Factor::Missing => None,
  }
}

pub(crate) fn edge_event_ranges(
  partition: &PartitionMarginalSparse,
  graph: &Graph,
  edge: GraphEdgeKey,
  states: ChildStates,
) -> Result<Vec<(usize, usize)>, Report> {
  let (_, child) = graph.edge_endpoints(edge)?;
  let edge_obs = partition
    .obs_edges
    .get(edge)
    .ok_or_else(|| make_internal_report!("Edge {edge} has no observation"))?;
  let ranges = edge_obs
    .fitch_subs()
    .iter()
    .map(|sub| (sub.pos(), sub.pos() + 1))
    .chain(edge_obs.indels.iter().map(|indel| indel.range))
    .chain(
      matches!(states, ChildStates::Unknown)
        .then(|| partition.obs_nodes[&child].unknown.iter().copied())
        .into_iter()
        .flatten(),
    )
    .collect_vec();
  Ok(range_union(&[ranges]))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum ChildStates {
  Unknown,
  Inherited,
}

pub(crate) fn extend_key(key: &[(usize, AsciiChar)], crossed: &[(usize, AsciiChar)]) -> Vec<(usize, AsciiChar)> {
  key
    .iter()
    .merge_join_by(crossed, |a, b| a.0.cmp(&b.0))
    .map(|entry| match entry {
      EitherOrBoth::Both(&own, _) | EitherOrBoth::Left(&own) => own,
      EitherOrBoth::Right(&crossed) => crossed,
    })
    .collect()
}

pub(crate) fn outside_message(
  reconstruction: &SparseReconstruction,
  graph: &Graph,
  edge: GraphEdgeKey,
) -> Result<SparseSeqDistribution, Report> {
  let (parent, _) = graph.edge_endpoints(edge)?;
  let forward = reconstruction
    .edges
    .forward
    .get(edge)
    .ok_or_else(|| make_internal_report!("Edge {edge} has no forward message"))?;
  let no_data = &reconstruction.edges.backward[&edge].child_no_data;
  let parent = &reconstruction.node_states[&parent];
  let message = &forward.msg_to_child;
  let mut fill = VarPosMap::default();
  for &(start, end) in no_data {
    for posteriors in [&parent.profile.variable, &parent.outside.variable] {
      for (pos, _) in posteriors.in_range(start, end) {
        if let Some(posterior) = posteriors.get(pos)
          && !message.variable.contains_key(pos)
          && !fill.contains_key(pos)
        {
          fill.insert(pos, posterior.state, posterior.dis);
        }
      }
    }
  }
  let groups = outside_groups(parent, no_data, message.variable.keys().copied());
  let mut variable = message.variable.clone();
  variable.merge(fill);
  Ok(SparseSeqDistribution {
    variable,
    partial: message
      .partial
      .iter()
      .filter_map(|group| {
        let ranges = range_difference(&group.ranges, no_data);
        (!ranges.is_empty()).then(|| PartialGroup {
          ranges,
          fixed: group.fixed.clone(),
        })
      })
      .chain(groups.iter().cloned())
      .collect(),
    ..message.clone()
  })
}

pub(crate) fn combine_keyed(
  frame: &dyn NodeSeq,
  frame_obs: &SparseNodeObs,
  messages: &[KeyedMessage<'_>],
  prior: Option<&Array1<f64>>,
  alphabet: &Alphabet,
) -> Result<SparseSeqDistribution, Report> {
  let frame = Frame::new(frame, frame_obs, alphabet)?;
  let sites = keyed_sites(&frame, messages, alphabet)?;
  let distributions = messages.iter().map(|keyed| keyed.message).collect::<Vec<_>>();
  let specs = keyed_specs(&frame, messages);
  combine_messages(
    &frame.composition,
    &distributions,
    &sites,
    alphabet,
    prior,
    Some(GroupInputs {
      sequence: frame.sequence,
      specs: &specs,
    }),
  )
}

fn keyed_specs(frame: &Frame<'_>, messages: &[KeyedMessage<'_>]) -> Vec<GroupSpec> {
  let distributions = messages.iter().map(|keyed| keyed.message).collect::<Vec<_>>();
  let missing = messages.iter().map(|keyed| keyed.no_data).collect::<Vec<_>>();
  group_specs(&distributions, &missing, &vec![false; messages.len()], &frame.gaps)
}

fn keyed_sites(
  frame: &Frame<'_>,
  messages: &[KeyedMessage<'_>],
  alphabet: &Alphabet,
) -> Result<CandidateSites, Report> {
  let points = messages
    .iter()
    .flat_map(|keyed| {
      keyed.message.variable.keys().map(|&pos| (pos, pos + 1)).chain(
        keyed
          .key
          .iter()
          .filter(|&&(pos, _)| !range_contains(keyed.no_data, pos))
          .map(|&(pos, _)| (pos, pos + 1)),
      )
    })
    .chain(frame.gaps.iter().copied())
    .collect_vec();
  let frame_states = states_at(frame.sequence, &range_union(&[points]));
  let frame_at = |pos: usize| key_state(&frame_states, pos);
  let mut events = CandidateSiteEvents::with_capacity(messages.len(), 0);
  for &(start, end) in &frame.gaps {
    for pos in start..end {
      events.or_insert(pos, SiteSlot::State, alphabet.gap());
    }
  }
  for keyed in messages {
    for (&pos, profile) in &keyed.message.variable {
      events.or_insert(pos, SiteSlot::State, profile.state);
    }
    for &(pos, state) in keyed
      .key
      .iter()
      .filter(|&&(pos, _)| !range_contains(keyed.no_data, pos))
    {
      let framed = frame_at(pos).ok_or_else(|| make_internal_report!("The frame has no state at site {pos}"))?;
      if state != framed {
        events.or_insert(pos, SiteSlot::State, framed);
      }
    }
  }
  let mut sites = events.finish();
  sites.relabel(|pos, state| match frame_at(pos) {
    _ if range_contains(&frame.gaps, pos) => alphabet.gap(),
    Some(framed) if alphabet.is_canonical(framed) || range_contains(frame.unknown, pos) => framed,
    _ => state,
  });
  sites.fill_missing_references(|index, pos, _| {
    let keyed = &messages[index];
    if range_contains(keyed.no_data, pos) {
      alphabet.unknown()
    } else {
      key_state(keyed.key, pos)
        .or_else(|| frame_at(pos))
        .unwrap_or_else(|| alphabet.unknown())
    }
  });
  Ok(sites)
}

struct Frame<'f> {
  sequence: &'f dyn NodeSeq,
  unknown: &'f [(usize, usize)],
  gaps: Vec<(usize, usize)>,
  composition: Composition,
}

impl<'f> Frame<'f> {
  fn new(sequence: &'f dyn NodeSeq, obs: &'f SparseNodeObs, alphabet: &Alphabet) -> Result<Self, Report> {
    let mut composition = obs.composition.clone();
    for (state, count) in alphabet
      .canonical()
      .zip(sequence.count_states(alphabet, &obs.unknown, &[]))
    {
      composition.adjust_count(state, isize::try_from(count)?);
    }
    Ok(Self {
      sequence,
      unknown: &obs.unknown,
      gaps: range_difference(&obs.non_char, &obs.unknown),
      composition,
    })
  }
}

#[derive(Clone, Copy)]
pub(crate) struct KeyedMessage<'a> {
  pub(crate) message: &'a SparseSeqDistribution,
  pub(crate) key: &'a [(usize, AsciiChar)],
  pub(crate) no_data: &'a [(usize, usize)],
}

pub(crate) fn states_at(sequence: &dyn NodeSeq, ranges: &[(usize, usize)]) -> Vec<(usize, AsciiChar)> {
  let mut states = Vec::with_capacity(ranges.iter().map(|(start, end)| end - start).sum());
  sequence.for_each_state(ranges, &mut |pos, state| states.push((pos, state)));
  states
}

fn key_state(key: &[(usize, AsciiChar)], pos: usize) -> Option<AsciiChar> {
  key
    .get(key.partition_point(|&(at, _)| at < pos))
    .filter(|&&(at, _)| at == pos)
    .map(|&(_, state)| state)
}
