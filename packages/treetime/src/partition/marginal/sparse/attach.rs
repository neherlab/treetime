use crate::alphabet::alphabet::Alphabet;
use crate::gtr::gtr::GTR;
use crate::hacks::fix_branch_length::fix_branch_length;
use crate::make_internal_report;
use crate::optimize::dispatch::optimal_branch_length;
use crate::partition::marginal::reconstruction::SparseReconstruction;
use crate::partition::marginal::sparse::candidate_sites::{CandidateSiteEvents, CandidateSites, SiteSlot};
use crate::partition::marginal::sparse::forward::outside_at_missing;
use crate::partition::marginal::sparse::message::{
  Factor, GroupSpec, combine_messages, group_specs, normalize_1d_inplace,
};
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::marginal::sparse::path_states::{NodeSeq, states_at};
use crate::partition::optimize::contribution::OptimizationContribution;
use crate::partition::optimize::sparse::{GroupedSiteContributions, PartitionContribution};
use crate::partition::storage::sparse::{FixedProfiles, PartialGroup, SparseNodeObs, SparseSeqDistribution};
use crate::seq::composition::Composition;
use eyre::Report;
use itertools::{EitherOrBoth, Itertools, izip};
use ndarray::{Array1, Array2, ArrayView2};
use std::collections::BTreeMap;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_primitives::{AsciiChar, LogLh};
use treetime_utils::cast::ToF64Exact;
use treetime_utils::interval::range::range_contains;
use treetime_utils::interval::range_difference::range_difference;
use treetime_utils::interval::range_union::range_union;

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum InsertionKind {
  SplitEdge,
  ExistingPolytomy,
}

const INSERTION_ROUNDS: usize = 2;

pub(super) fn optimize_insertion(
  parts: &[SparseReconstruction],
  tables: &[KeyedSiteTable],
  mut lengths: AttachLengths,
  kind: InsertionKind,
) -> Result<(AttachLengths, LogLh), Report> {
  let total_length = parts.iter().map(|part| part.partition.length).sum();
  let mut profiles = izip!(parts, tables)
    .map(|(part, table)| table.propagated(part, lengths, kind))
    .collect_vec();
  let (rounds, arms) = match kind {
    InsertionKind::SplitEdge => (INSERTION_ROUNDS, 0..3),
    InsertionKind::ExistingPolytomy => (1, 2..3),
  };
  for _ in 0..rounds {
    for arm in arms.clone() {
      let contributions = izip!(parts, tables, &profiles)
        .map(|(part, table, columns)| table.arm_contribution(&part.gtr, columns, arm))
        .collect_vec();
      let length = match arm {
        0 => &mut lengths.to_parent,
        1 => &mut lengths.to_child,
        _ => &mut lengths.to_subtree,
      };
      let next = optimal_branch_length(&contributions, *length, total_length)?;
      if next.to_bits() != length.to_bits() {
        *length = next;
        for (part, table, columns) in izip!(parts, tables, &mut profiles) {
          columns[arm] = table.propagate_arm(part, arm, next);
        }
      }
    }
  }
  let log_lh = izip!(tables, &profiles)
    .map(|(table, columns)| table.log_lh(columns))
    .sum();
  Ok((lengths, log_lh))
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
        *count = count
          .checked_sub(1)
          .ok_or_else(|| make_internal_report!("Explicit sites exceed frame composition for {state}"))?;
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
          *total = total
            .checked_sub(count)
            .ok_or_else(|| make_internal_report!("Grouped sites exceed frame composition for {state}"))?;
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

  fn propagate_arm(&self, part: &SparseReconstruction, arm: usize, length: f64) -> Array2<f64> {
    let matrix = propagator(part, length);
    let mut column = self.profiles[arm].dot(&if arm == 0 { matrix.reversed_axes() } else { matrix });
    for (mut row, &present) in column.rows_mut().into_iter().zip(&self.has_data[arm]) {
      if !present {
        row.fill(1.0);
      }
    }
    column
  }

  pub(super) fn propagated(
    &self,
    part: &SparseReconstruction,
    lengths: AttachLengths,
    kind: InsertionKind,
  ) -> [Array2<f64>; 3] {
    let lengths = [lengths.to_parent, lengths.to_child, lengths.to_subtree];
    std::array::from_fn(|arm| {
      if arm == 0 && kind == InsertionKind::ExistingPolytomy {
        self.profiles[arm].clone()
      } else {
        self.propagate_arm(part, arm, lengths[arm])
      }
    })
  }

  pub(super) fn log_lh(&self, columns: &[Array2<f64>; 3]) -> LogLh {
    let mut product = &columns[0] * &columns[1];
    product *= &columns[2];
    let sites: f64 = izip!(product.rows(), &self.counts)
      .map(|(row, &count)| count * row.sum().ln())
      .sum();
    self.log_lh + LogLh::new(sites)
  }

  fn arm_contribution(&self, gtr: &GTR, columns: &[Array2<f64>; 3], arm: usize) -> OptimizationContribution {
    let a = (arm + 1) % 3;
    let b = (arm + 2) % 3;
    let mut rest = &columns[a] * &columns[b];
    let has_data = izip!(&self.has_data[a], &self.has_data[b])
      .map(|(&x, &y)| x || y)
      .collect_vec();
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
  if no_data.is_empty() {
    return Ok(message.clone());
  }
  let outside = outside_at_missing(parent, no_data, &message.variable);
  let mut variable = message.variable.clone();
  variable.merge(outside.variable);
  Ok(SparseSeqDistribution {
    variable,
    partial: message
      .partial
      .iter()
      .filter_map(|group| {
        let ranges = range_difference(&group.ranges, no_data);
        (!ranges.is_empty()).then(|| PartialGroup {
          ranges: ranges.into(),
          fixed: group.fixed.clone(),
        })
      })
      .chain(outside.groups.iter().cloned())
      .collect(),
    fixed: message.fixed.clone(),
    log_lh: message.log_lh,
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
    frame.sequence,
    specs,
  )
}

fn keyed_specs(frame: &Frame<'_>, messages: &[KeyedMessage<'_>]) -> Vec<GroupSpec> {
  let distributions = messages.iter().map(|keyed| keyed.message).collect::<Vec<_>>();
  let missing = messages.iter().map(|keyed| keyed.no_data).collect::<Vec<_>>();
  group_specs(&distributions, &missing, None, &frame.gaps).collect()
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

fn key_state(key: &[(usize, AsciiChar)], pos: usize) -> Option<AsciiChar> {
  key
    .get(key.partition_point(|&(at, _)| at < pos))
    .filter(|&&(at, _)| at == pos)
    .map(|&(_, state)| state)
}
