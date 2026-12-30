use crate::partition::marginal::sparse::backward::own_state;
use crate::partition::marginal::sparse::candidate_sites::{CandidateSiteEvents, CandidateSites, SiteSlot};
use crate::partition::marginal::sparse::message::{
  GroupSpec, Operand, Operation, ProfileSpace, SiteRows, combine_messages, group_specs, site_rows,
};
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::marginal::sparse::path_states::{NodeSeq, PathStates, ReferenceSeq};
use crate::partition::storage::observation_ranges::ObservationRanges;
use crate::partition::storage::sparse::{
  FitchSeqDistribution, RangedTables, SharedProfiles, SiteProfile, SparseNodeObs, SparseSeqDistribution,
};
use eyre::Report;
use itertools::Itertools;
use ndarray::Array1;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::node::GraphNodeKey;
use treetime_primitives::{AsciiChar, LogLh};
use treetime_utils::cast::ToF64Exact;
use treetime_utils::interval::range::range_contains;
use treetime_utils::interval::range_difference::range_difference;
use treetime_utils::interval::range_intersection::range_intersection;
use treetime_utils::interval::range_union::range_union;

/// A vertex at which messages are multiplied, with the ranges where its subtree has no data.
#[derive(Clone, Copy)]
pub(crate) struct Vertex<'a> {
  pub(crate) partition: &'a PartitionMarginalSparse,
  pub(crate) states: &'a PathStates<'a>,
  pub(crate) key: GraphNodeKey,
  pub(crate) obs: &'a SparseNodeObs,
  pub(crate) no_data: &'a [(usize, usize)],
  pub(crate) read_through: &'a [(usize, usize)],
}

#[derive(Clone, Debug, Default)]
pub(crate) struct ReadThrough {
  adjusted: Option<SparseNodeObs>,
  ranges: Vec<(usize, usize)>,
}

impl ReadThrough {
  pub(crate) fn new(
    partition: &PartitionMarginalSparse,
    states: &PathStates<'_>,
    key: GraphNodeKey,
    obs: &SparseNodeObs,
    no_data: &[(usize, usize)],
  ) -> Result<Self, Report> {
    let gapped = range_difference(&obs.ranges.non_char, no_data);
    if gapped.is_empty() {
      return Ok(Self::default());
    }
    let node = states.node(key);
    let ranges = range_difference(&gapped, &node.ancestral_gaps(&gapped));
    if ranges.is_empty() {
      return Ok(Self::default());
    }
    let alphabet = &partition.alphabet;
    let mut composition = obs.composition.clone();
    for (state, count) in alphabet
      .canonical()
      .zip(node.count_ancestral_states(alphabet, &ranges, &[]))
    {
      composition.adjust_count(state, isize::try_from(count)?);
    }
    let adjusted = SparseNodeObs {
      ranges: ObservationRanges::new(obs.ranges.unknown.clone(), range_difference(&obs.ranges.gaps, &ranges)),
      composition,
      fitch: FitchSeqDistribution::default(),
    };
    Ok(Self {
      adjusted: Some(adjusted),
      ranges,
    })
  }

  pub(crate) fn obs<'o>(&'o self, own: &'o SparseNodeObs) -> &'o SparseNodeObs {
    self.adjusted.as_ref().unwrap_or(own)
  }

  pub(crate) fn ranges(&self) -> &[(usize, usize)] {
    &self.ranges
  }
}

/// A message arriving at a vertex as an operand of the product, and where its rows are indexed.
pub(crate) struct VertexFactor<'a> {
  pub(crate) operand: Operand<'a>,
  pub(crate) side: FactorSide<'a>,
}

impl<'a> VertexFactor<'a> {
  /// A message of probabilities that the product multiplies.
  pub(crate) const fn new(message: &'a SparseSeqDistribution, side: FactorSide<'a>) -> Self {
    Self {
      operand: Operand::multiply(message),
      side,
    }
  }

  /// The same message, holding log-probabilities.
  pub(crate) const fn in_log_space(mut self) -> Self {
    self.operand.space = ProfileSpace::LogProbability;
    self
  }

  /// The same message, divided out of the product.
  pub(crate) const fn divided(mut self) -> Self {
    self.operand.operation = Operation::Divide;
    self
  }

  const fn message(&self) -> &'a SparseSeqDistribution {
    self.operand.message
  }
}

#[derive(Clone, Copy)]
pub(crate) enum FactorSide<'a> {
  /// The message from a child, propagated to the vertex, with rows indexed by the states of the child.
  Child {
    child: GraphNodeKey,
    edge: GraphEdgeKey,
    no_data: &'a [(usize, usize)],
  },
  /// The message from the parent, propagated to the vertex, with rows indexed by the states of the parent.
  Parent { edge: GraphEdgeKey },
  /// A product of messages at the vertex, with rows indexed by the states of the vertex.
  Vertex,
  /// A message from a node that is not a neighbour of the vertex, propagated to the vertex, with rows indexed by the
  /// states of that node. The key lists, sorted by position, every position where the state of that node differs from
  /// the state of the vertex, as `(position, state of the vertex, state of the node)`. Only the placement prototype
  /// builds one, so far.
  Remote {
    key: &'a [(usize, AsciiChar, AsciiChar)],
    no_data: &'a [(usize, usize)],
    /// The gaps of that node, which tell a gap from an unknown where it has no data.
    gaps: &'a [(usize, usize)],
  },
}

/// The state of the node of a remote message at a position, given the state of the vertex there.
fn remote_state(key: &[(usize, AsciiChar, AsciiChar)], pos: usize, vertex_state: AsciiChar) -> AsciiChar {
  key
    .binary_search_by_key(&pos, |&(at, _, _)| at)
    .map_or(vertex_state, |found| key[found].2)
}

/// The state of the vertex at a position, given the state of the node of a remote message there.
fn vertex_state_of_remote(key: &[(usize, AsciiChar, AsciiChar)], pos: usize, remote: AsciiChar) -> AsciiChar {
  key
    .binary_search_by_key(&pos, |&(at, _, _)| at)
    .map_or(remote, |found| key[found].1)
}

/// The layout that a product must respect besides its factors: the tables of the message on the other side of the
/// edge it is sent along, and the ranges where that side has no data. The layout splits groups of ranges but does not
/// enter the product. Groups where that side has no data are kept even if their rows equal the default rows.
#[derive(Clone, Copy)]
pub(crate) struct OutputLayout<'a> {
  pub(crate) tables: &'a RangedTables,
  pub(crate) no_data: &'a [(usize, usize)],
}

/// The product of the messages arriving at a vertex, on the sites where its subtree has data.
///
/// The backward pass multiplies the messages of all children, the forward pass those of the parent and all children
/// but one, or divides one child out of the product of all. With a weight, the product includes the prior. The output
/// space says whether the product holds probabilities or log-probabilities.
pub(crate) fn vertex_product(
  vertex: &Vertex<'_>,
  factors: &[VertexFactor<'_>],
  layout: Option<OutputLayout<'_>>,
  gtr_weight: Option<&Array1<f64>>,
  output: ProfileSpace,
) -> Result<SparseSeqDistribution, Report> {
  let sequence = ReferenceSeq(vertex.states.node(vertex.key));
  vertex_product_inner(
    vertex,
    &sequence,
    SiteLabels::FromFactors,
    factors,
    layout,
    gtr_weight,
    output,
    None,
  )
}

/// The same product, with the states of the vertex read by something other than the node itself, which also labels
/// the candidate sites. A placement reads the states a node inherits where it has none of its own.
pub(crate) fn vertex_product_with_sequence(
  vertex: &Vertex<'_>,
  sequence: &dyn NodeSeq,
  factors: &[VertexFactor<'_>],
  gtr_weight: Option<&Array1<f64>>,
  output: ProfileSpace,
  saturated_below: Option<f64>,
) -> Result<SparseSeqDistribution, Report> {
  vertex_product_inner(
    vertex,
    sequence,
    SiteLabels::FromSequence,
    factors,
    None,
    gtr_weight,
    output,
    saturated_below,
  )
}

/// Where the states of the vertex at the candidate sites come from.
#[derive(Clone, Copy, PartialEq, Eq)]
enum SiteLabels {
  /// From the factors: the substitutions of the edges and the states of the rows, as the passes read them.
  FromFactors,
  /// From the sequence of the vertex, as a placement reads it.
  FromSequence,
}

#[expect(clippy::too_many_arguments, reason = "the inputs of one vertex product")]
fn vertex_product_inner(
  vertex: &Vertex<'_>,
  sequence: &dyn NodeSeq,
  labels: SiteLabels,
  factors: &[VertexFactor<'_>],
  layout: Option<OutputLayout<'_>>,
  gtr_weight: Option<&Array1<f64>>,
  output: ProfileSpace,
  saturated_below: Option<f64>,
) -> Result<SparseSeqDistribution, Report> {
  let sites = candidate_sites(vertex, sequence, labels, factors);
  let operands = factors.iter().map(|factor| factor.operand).collect_vec();
  let Saturated { ranges, log_lh } = saturated_below
    .filter(|_| layout.is_none())
    .and_then(|bound| saturated_ranges(vertex, sequence, factors, &sites, bound))
    .unwrap_or_default();
  let mut product = with_group_specs(vertex, factors, layout, &ranges, |specs| {
    combine_messages(
      &vertex.obs.composition,
      &operands,
      &sites,
      &vertex.partition.alphabet,
      gtr_weight,
      sequence,
      specs,
      vertex.partition.fold,
      output,
    )
  })?;
  product.log_lh += log_lh;
  Ok(product)
}

#[cfg(test)]
thread_local! {
  static SATURATED_SITES: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

#[cfg(test)]
pub(crate) fn take_saturated_sites() -> usize {
  SATURATED_SITES.with(|count| count.replace(0))
}

#[derive(Default)]
struct Saturated {
  ranges: Vec<(usize, usize)>,
  log_lh: LogLh,
}

fn largest_off_diagonal(rows: &[SiteProfile]) -> f64 {
  rows
    .iter()
    .enumerate()
    .flat_map(|(index, row)| {
      row
        .iter()
        .enumerate()
        .filter(move |&(other, _)| other != index)
        .map(move |(_, &v)| v - row[index])
    })
    .fold(f64::NEG_INFINITY, f64::max)
}

fn saturated_ranges(
  vertex: &Vertex<'_>,
  sequence: &dyn NodeSeq,
  factors: &[VertexFactor<'_>],
  sites: &CandidateSites,
  bound: f64,
) -> Option<Saturated> {
  let Vertex {
    partition,
    obs,
    no_data,
    ..
  } = *vertex;
  let alphabet = &partition.alphabet;
  let canonical = alphabet.canonical().collect_vec();
  let log_rows = |factor: &VertexFactor<'_>, profiles: &SharedProfiles| {
    canonical
      .iter()
      .map(|&state| {
        profiles
          .get(state)
          .map(|profile| factor.operand.log_row(ProfileSpace::LogProbability, &profile.dis))
      })
      .collect::<Option<Vec<_>>>()
  };
  let mut defaults = Vec::with_capacity(factors.len());
  let mut level = 0.0;
  for factor in factors {
    if factor.operand.operation == Operation::Divide {
      return None;
    }
    let rows = log_rows(factor, &factor.message().shared.default)?;
    let largest = largest_off_diagonal(&rows);
    level += largest;
    defaults.push((rows, largest));
  }
  (level < bound).then_some(())?;
  let mut events: Vec<(usize, f64)> = vec![];
  let mut pieces: Vec<(usize, Option<Vec<SiteProfile>>, Vec<(usize, usize)>)> = vec![];
  for (index, factor) in factors.iter().enumerate() {
    let largest = defaults[index].1;
    for table in factor.message().shared.ranged.tables() {
      let rows = log_rows(factor, &table.profiles)?;
      let deficit = largest_off_diagonal(&rows) - largest;
      for &(start, end) in table.ranges.iter() {
        events.push((start, deficit));
        events.push((end, -deficit));
      }
      pieces.push((index, Some(rows), table.ranges.to_vec()));
    }
    let missing = match factor.side {
      FactorSide::Child { no_data, .. } | FactorSide::Remote { no_data, .. } => {
        range_difference(no_data, &obs.ranges.non_char)
      },
      FactorSide::Parent { .. } | FactorSide::Vertex => vec![],
    };
    for &(start, end) in &missing {
      events.push((start, -largest));
      events.push((end, largest));
    }
    if !missing.is_empty() {
      pieces.push((index, None, missing));
    }
  }
  events.sort_by_key(|&(pos, _)| pos);
  let mut saturated: Vec<(usize, usize)> = vec![];
  let mut from = 0;
  let mut next_event = 0;
  loop {
    let to = events.get(next_event).map_or(partition.length, |&(pos, _)| pos);
    if to > from && level < bound {
      match saturated.last_mut() {
        Some(last) if last.1 == from => last.1 = to,
        _ => saturated.push((from, to)),
      }
    }
    if next_event == events.len() {
      break;
    }
    while let Some(&(pos, change)) = events.get(next_event)
      && pos == to
    {
      level += change;
      next_event += 1;
    }
    from = to;
  }
  let exclude = range_union(&[obs.ranges.non_char.clone(), no_data.to_vec()]);
  let saturated = range_difference(&saturated, &exclude);
  if saturated.is_empty() {
    return None;
  }
  #[cfg(test)]
  SATURATED_SITES
    .with(|count| count.set(count.get() + saturated.iter().map(|(start, end)| end - start).sum::<usize>()));
  let listed = sites.iter().map(|(pos, _, _)| pos).collect_vec();
  let mut log_lh = 0.0;
  for (index, rows, ranges) in pieces {
    let clipped = range_intersection(&[ranges, saturated.clone()]);
    if clipped.is_empty() {
      continue;
    }
    let defaults = &defaults[index].0;
    let counts = sequence.count_states(alphabet, &clipped, &listed);
    for (state, &count) in counts.iter().enumerate() {
      if count > 0 {
        let own = rows.as_ref().map_or(0.0, |rows| rows[state][state]);
        log_lh += count.to_f64_exact() * (own - defaults[state][state]);
      }
    }
  }
  Some(Saturated {
    ranges: saturated,
    log_lh: LogLh::new(log_lh),
  })
}

/// The rows of the product of the factors at the vertex before they are multiplied, with the states of the vertex read
/// by `sequence`, as a placement reads them. Each factor gives its message as it is, unpropagated.
pub(crate) fn vertex_site_rows(
  vertex: &Vertex<'_>,
  sequence: &dyn NodeSeq,
  factors: &[VertexFactor<'_>],
) -> Result<SiteRows, Report> {
  let sites = candidate_sites(vertex, sequence, SiteLabels::FromSequence, factors);
  let messages = factors.iter().map(VertexFactor::message).collect_vec();
  with_group_specs(vertex, factors, None, &[], |specs| {
    site_rows(
      &vertex.obs.composition,
      &messages,
      &sites,
      &vertex.partition.alphabet,
      sequence,
      specs,
    )
  })
}

/// The explicit sites of a product at the vertex: every position where a factor has a row of its own, a change of an
/// edge or a key, or the vertex is gapped, with the state of the vertex and the state each factor reads its rows by.
fn candidate_sites(
  vertex: &Vertex<'_>,
  sequence: &dyn NodeSeq,
  labels: SiteLabels,
  factors: &[VertexFactor<'_>],
) -> CandidateSites {
  let Vertex {
    partition,
    states,
    key,
    obs,
    no_data,
    read_through,
  } = *vertex;
  let alphabet = &partition.alphabet;
  let n_events: usize = factors
    .iter()
    .map(|factor| {
      let subs = match factor.side {
        FactorSide::Child { edge, .. } | FactorSide::Parent { edge } => partition.obs_edges()[&edge].fitch_subs().len(),
        FactorSide::Vertex => 0,
        FactorSide::Remote { key, .. } => key.len(),
      };
      2 * subs + factor.message().variable.len()
    })
    .sum();

  let gapped = range_difference(&obs.ranges.non_char, no_data);
  let n_events = n_events + gapped.iter().map(|(start, end)| end - start).sum::<usize>();
  let mut events = CandidateSiteEvents::with_capacity(factors.len(), n_events);
  for pos in gapped.iter().flat_map(|&(start, end)| start..end) {
    events.or_insert(pos, SiteSlot::State, alphabet.gap());
  }
  for (index, factor) in factors.iter().enumerate() {
    match factor.side {
      FactorSide::Child { edge, .. } => {
        for mutation in partition.obs_edges()[&edge].fitch_subs() {
          events.insert(mutation.pos(), SiteSlot::State, mutation.reff());
          events.insert(mutation.pos(), SiteSlot::Reference(index), mutation.qry());
        }
        for (pos, profile) in &factor.message().variable {
          events.or_insert(
            *pos,
            SiteSlot::State,
            states.likelihood_parent_state(edge, *pos, profile.state),
          );
        }
      },
      FactorSide::Parent { edge } => {
        for mutation in partition.obs_edges()[&edge].fitch_subs() {
          events.or_insert(mutation.pos(), SiteSlot::State, mutation.qry());
          events.insert(mutation.pos(), SiteSlot::Reference(index), mutation.reff());
        }
        for (pos, profile) in &factor.message().variable {
          if range_contains(no_data, *pos) {
            continue;
          }
          // Where the vertex has a state but the edge deletes it, which only a placement meets, the vertex keeps the
          // state of the parent, read through the deletion.
          let state = if range_contains(&obs.ranges.non_char, *pos) {
            profile.state
          } else {
            let child_state = states.likelihood_child_state(edge, *pos, profile.state);
            if alphabet.is_canonical(child_state) {
              child_state
            } else {
              profile.state
            }
          };
          events.or_insert(*pos, SiteSlot::State, state);
          events.or_insert(*pos, SiteSlot::Reference(index), profile.state);
        }
      },
      FactorSide::Vertex => {
        for (pos, profile) in &factor.message().variable {
          if !range_contains(no_data, *pos) {
            events.or_insert(*pos, SiteSlot::State, profile.state);
          }
        }
      },
      FactorSide::Remote {
        key,
        no_data: remote_no_data,
        ..
      } => {
        for &(pos, vertex_state, remote) in key {
          if !range_contains(remote_no_data, pos) && !range_contains(no_data, pos) {
            events.or_insert(pos, SiteSlot::State, vertex_state);
            events.insert(pos, SiteSlot::Reference(index), remote);
          }
        }
        for (pos, profile) in &factor.message().variable {
          if range_contains(remote_no_data, *pos) || range_contains(no_data, *pos) {
            continue;
          }
          // Where the vertex has no state of its own, the row stands for the state of the remote node.
          let state = if range_contains(&obs.ranges.non_char, *pos) {
            profile.state
          } else {
            vertex_state_of_remote(key, *pos, profile.state)
          };
          events.or_insert(*pos, SiteSlot::State, state);
          events.or_insert(*pos, SiteSlot::Reference(index), profile.state);
        }
      },
    }
  }
  {
    // Read through deletions, an insertion where the upper end has a state is a substitution, which the edges list as
    // explicit sites.
    for (index, factor) in factors.iter().enumerate() {
      let (child, upper_is_vertex) = match factor.side {
        FactorSide::Child { child, .. } => (child, true),
        FactorSide::Parent { .. } => (key, false),
        FactorSide::Vertex | FactorSide::Remote { .. } => continue,
      };
      for &(pos, upper, lower) in states.insertion_changes(child) {
        if !alphabet.is_canonical(upper) || range_contains(no_data, pos) {
          continue;
        }
        let (vertex_state, reference) = if upper_is_vertex {
          (upper, lower)
        } else {
          (lower, upper)
        };
        events.insert(pos, SiteSlot::State, vertex_state);
        events.insert(pos, SiteSlot::Reference(index), reference);
      }
    }
  }
  let mut sites = events.finish();
  sites.relabel(|pos, state| own_state(alphabet, obs, pos, state));
  let relabeled = match labels {
    SiteLabels::FromSequence => sites
      .iter()
      .filter(|&(pos, _, _)| !range_contains(&obs.ranges.non_char, pos))
      .map(|(pos, _, _)| (pos, pos + 1))
      .collect_vec(),
    SiteLabels::FromFactors => sites
      .iter()
      .filter(|&(pos, _, _)| range_contains(read_through, pos))
      .map(|(pos, _, _)| (pos, pos + 1))
      .collect_vec(),
  };
  // Every candidate site where the vertex has a state takes it from the sequence, in one walk over the sites. The
  // states that the factors give are those of rows, which at a node gapped in the passes is only the most likely
  // state, and an indel gives none where a placement reads the vertex through a deletion.
  let points = relabeled;
  if !points.is_empty() {
    let mut states = Vec::with_capacity(points.len());
    sequence.for_each_state(&points, &mut |pos, state| states.push((pos, state)));
    // Both the sites and the states are ordered by position, so one pass merges them.
    let mut states = states.into_iter().peekable();
    sites.relabel(|pos, state| {
      while states.next_if(|&(at, _)| at < pos).is_some() {}
      states.next_if(|&(at, _)| at == pos).map_or(state, |(_, found)| found)
    });
  }
  sites.fill_missing_references(|index, pos, state| match factors[index].side {
    FactorSide::Child { child, edge, no_data } => {
      if range_contains(no_data, pos) {
        if range_contains(&partition.obs_nodes()[&child].ranges.gaps, pos) {
          alphabet.gap()
        } else {
          alphabet.unknown()
        }
      } else {
        let child_state = states.likelihood_child_state(edge, pos, state);
        if alphabet.is_canonical(child_state) {
          child_state
        } else {
          state
        }
      }
    },
    FactorSide::Parent { edge } => states.likelihood_parent_state(edge, pos, state),
    FactorSide::Vertex => state,
    FactorSide::Remote { key, no_data, gaps } => {
      if range_contains(no_data, pos) {
        if range_contains(gaps, pos) {
          alphabet.gap()
        } else {
          alphabet.unknown()
        }
      } else {
        let remote = remote_state(key, pos, state);
        if alphabet.is_canonical(remote) { remote } else { state }
      }
    },
  });
  sites
}

/// The groups of ranges on which every factor has the same row, handed to `visit`.
fn with_group_specs<R>(
  vertex: &Vertex<'_>,
  factors: &[VertexFactor<'_>],
  layout: Option<OutputLayout<'_>>,
  saturated: &[(usize, usize)],
  visit: impl FnOnce(&mut dyn Iterator<Item = GroupSpec>) -> R,
) -> R {
  let Vertex { obs, no_data, .. } = *vertex;
  let mut layers = factors
    .iter()
    .map(|factor| &factor.message().shared.ranged)
    .collect_vec();
  let mut missing = factors
    .iter()
    .map(|factor| match factor.side {
      FactorSide::Child { no_data, .. } | FactorSide::Remote { no_data, .. } => {
        range_difference(no_data, &obs.ranges.non_char)
      },
      FactorSide::Parent { .. } | FactorSide::Vertex => vec![],
    })
    .collect_vec();
  if let Some(layout) = layout {
    layers.push(layout.tables);
    missing.push(range_difference(layout.no_data, &obs.ranges.non_char));
  }
  let missing = missing.iter().map(Vec::as_slice).collect_vec();
  let exclude = range_union(&[obs.ranges.non_char.clone(), no_data.to_vec(), saturated.to_vec()]);
  let n_factors = factors.len();
  let preserve = layout.map(|_| n_factors);
  // The layout only splits the groups: it is not a factor of the product.
  let mut specs = group_specs(&layers, &missing, preserve, &exclude).map(|spec| GroupSpec {
    factors: spec
      .factors
      .into_iter()
      .filter(|&(index, _)| index < n_factors)
      .collect(),
    ..spec
  });
  visit(&mut specs)
}
