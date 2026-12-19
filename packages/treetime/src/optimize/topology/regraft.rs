use crate::branch_lengths::branch_lengths_or_zero;
use crate::cancel::Cancel;
use crate::optimize::params::RegraftSettings;
use crate::partition::assembly::AlignmentGroup;
use crate::partition::marginal::reconstruction::SparseReconstruction;
use crate::partition::marginal::sparse::alignment_indels::{
  assembled_edge_indels, sparse_alignment_groups, store_edge_indels,
};
use crate::partition::marginal::sparse::partition::PartitionMarginalSparse;
use crate::partition::marginal::sparse::path_states::{PathStates, states_at};
use crate::partition::marginal::sparse::regraft_round::{
  RegraftMove, non_overlapping, path_nodes, propose_moves_where,
};
use crate::partition::marginal::sparse::walk::{Regraft, apply_regraft};
use crate::partition::storage::sparse::{FitchSeqDistribution, SparseEdgeObs, SparseNodeObs, SparseNodeState};
use crate::seq::indel::{InDel, compute_node_ranges, state_indels};
use crate::seq::mutation::state_subs;
use eyre::Report;
use itertools::{Itertools, izip};
use std::collections::{BTreeMap, BTreeSet};
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::node_names::NodeNames;
use treetime_graph::schedule::GraphSchedule;
use treetime_primitives::AsciiChar;
use treetime_utils::interval::range::range_contains;
use treetime_utils::interval::range_difference::range_difference;
use treetime_utils::interval::range_union::range_union;
use treetime_utils::make_internal_report;

pub(crate) fn regraft_round_in_partitions(
  graph: &mut Graph,
  sparse: &mut [SparseReconstruction],
  settings: RegraftSettings,
  branch_lengths: &mut EdgeMap<Option<f64>>,
  names: &mut NodeNames,
  memory: &mut RegraftMemory,
  cancel: &dyn Cancel,
) -> Result<RegraftRound, Report> {
  let mut lengths = branch_lengths_or_zero(branch_lengths);
  let full = memory.touched.is_none();
  let proposed = propose_moves_where(sparse, graph, &lengths, settings, cancel, |edge| memory.due(edge))?;
  let candidates = proposed
    .moves
    .iter()
    .map(|regraft_move| regraft_move.pruned)
    .collect_vec();
  let chosen = non_overlapping(graph, proposed.moves)?;
  let n_nodes = graph.num_nodes();
  let changed = regraft_moves_in_partitions(graph, sparse, &mut lengths, &chosen)?;
  let new_nodes = graph
    .get_nodes()
    .map(|node| node.key())
    .filter(|node| node.as_usize() >= n_nodes)
    .collect_vec();
  for &node in &new_nodes {
    names.name_new_node(node);
  }
  for edge in changed {
    branch_lengths.insert(edge, lengths.get(edge).copied());
  }
  let applied = chosen
    .iter()
    .map(|regraft_move| regraft_move.pruned)
    .collect::<BTreeSet<_>>();
  memory.record(
    proposed.domains,
    candidates
      .into_iter()
      .filter(|pruned| !applied.contains(pruned))
      .collect(),
    chosen
      .iter()
      .flat_map(|regraft_move| regraft_move.footprint.iter().copied())
      .chain(new_nodes)
      .collect(),
  );
  Ok(RegraftRound {
    places: proposed.places,
    walked: proposed.walked,
    full,
    moves: chosen.len(),
    gain: chosen.iter().map(|regraft_move| regraft_move.gain).sum(),
  })
}

pub(crate) struct RegraftRound {
  pub(crate) places: usize,
  pub(crate) walked: usize,
  pub(crate) full: bool,
  pub(crate) moves: usize,
  pub(crate) gain: f64,
}

#[derive(Default)]
pub(crate) struct RegraftMemory {
  domains: BTreeMap<GraphEdgeKey, Vec<GraphNodeKey>>,
  crowded: BTreeSet<GraphEdgeKey>,
  touched: Option<BTreeSet<GraphNodeKey>>,
}

impl RegraftMemory {
  pub(crate) fn due(&self, edge: GraphEdgeKey) -> bool {
    let Some(touched) = &self.touched else {
      return true;
    };
    self.crowded.contains(&edge)
      || self
        .domains
        .get(&edge)
        .is_none_or(|domain| domain.iter().any(|node| touched.contains(node)))
  }

  pub(crate) fn record(
    &mut self,
    domains: Vec<(GraphEdgeKey, Vec<GraphNodeKey>)>,
    crowded: BTreeSet<GraphEdgeKey>,
    touched: BTreeSet<GraphNodeKey>,
  ) {
    self.domains.extend(domains);
    self.crowded = crowded;
    self.touched = (!touched.is_empty()).then_some(touched);
  }

  pub(crate) fn touch_relinked(&mut self, before: &BTreeSet<(GraphNodeKey, GraphNodeKey)>, graph: &Graph) {
    if let Some(touched) = &mut self.touched {
      let after = Self::links(graph);
      touched.extend(
        before
          .symmetric_difference(&after)
          .flat_map(|&link| <[GraphNodeKey; 2]>::from(link)),
      );
    }
  }

  pub(crate) fn links(graph: &Graph) -> BTreeSet<(GraphNodeKey, GraphNodeKey)> {
    graph.get_edges().map(|edge| (edge.source(), edge.target())).collect()
  }
}

pub(crate) fn regraft_moves_in_partitions(
  graph: &mut Graph,
  sparse: &mut [SparseReconstruction],
  branch_lengths: &mut EdgeMap<f64>,
  moves: &[RegraftMove],
) -> Result<BTreeSet<GraphEdgeKey>, Report> {
  let mut changed = BTreeSet::new();
  if moves.is_empty() {
    return Ok(changed);
  }
  let groups = sparse_alignment_groups(sparse)?;
  for regraft_move in moves {
    changed.extend(regraft_in_partitions(
      graph,
      sparse,
      &groups,
      branch_lengths,
      regraft_move.pruned,
      &regraft_move.regraft,
    )?);
  }
  Ok(changed)
}

pub(crate) fn regraft_in_partitions(
  graph: &mut Graph,
  sparse: &mut [SparseReconstruction],
  groups: &[AlignmentGroup],
  branch_lengths: &mut EdgeMap<f64>,
  pruned: GraphEdgeKey,
  regraft: &Regraft,
) -> Result<Vec<GraphEdgeKey>, Report> {
  let schedule = GraphSchedule::new(graph)?;
  let region = MoveRegion::new(graph, &schedule, pruned, regraft.edge)?;
  let before = sparse
    .iter()
    .map(|part| Before::new(part, graph, &schedule, &region))
    .collect::<Result<Vec<_>, Report>>()?;

  apply_regraft(graph, branch_lengths, pruned, regraft)?;
  let rewrite = Rewrite::new(graph, &region)?;
  let mut boundaries = Vec::new();
  for group in groups {
    for &edge in &rewrite.edges {
      let has_pieces =
        group.partitions.iter().any(|&index| {
          sparse[index].partition.obs_edges.get(edge).is_some_and(|obs| {
            obs.indels.len() > 1 || obs.indels.first().is_some_and(|indel| indel.split_from.is_some())
          })
        });
      if has_pieces {
        let previous = assembled_edge_indels(group, sparse, edge)?;
        let starts = previous
          .iter()
          .filter(|event| !event.is_deletion())
          .sorted_by_key(|event| event.range)
          .tuple_windows()
          .filter(|(left, right)| touches(left, right))
          .map(|(_, right)| right.range.0)
          .collect_vec();
        if !starts.is_empty() {
          boundaries.push((group, edge, starts));
        }
      }
    }
  }
  for (part, before) in izip!(sparse.iter_mut(), &before) {
    if !part.node_states.contains_key(rewrite.moved) {
      part.node_states.insert(rewrite.moved, SparseNodeState::default());
    }
    let states = rewrite.node_states(graph, &mut part.partition, before)?;
    rewrite.edge_events(graph, &mut part.partition, before, &states)?;
    for &edge in &rewrite.edges {
      part.edges.estimates.remove(edge);
      part.edges.forward.remove(edge);
    }
  }
  for (group, edge, starts) in boundaries {
    let indels = assembled_edge_indels(group, sparse, edge)?;
    let events = indels
      .into_iter()
      .flat_map(|indel| split_insertions(indel, &starts))
      .collect_vec();
    store_edge_indels(group, sparse, edge, &events)?;
  }
  Ok(rewrite.edges)
}

struct Rewrite<'a> {
  schedule: GraphSchedule<'a>,
  moved: GraphNodeKey,
  moved_base: GraphNodeKey,
  order: Vec<GraphNodeKey>,
  edges: Vec<GraphEdgeKey>,
}

impl<'a> Rewrite<'a> {
  fn new(graph: &'a Graph, region: &MoveRegion) -> Result<Self, Report> {
    let (moved, _) = graph
      .node_parent(region.subtree_root)?
      .ok_or_else(|| make_internal_report!("The regrafted subtree below edge {} has no parent", region.pruned))?;
    let affected = region
      .path
      .iter()
      .copied()
      .chain([moved])
      .filter(|&node| !graph.is_leaf(node))
      .collect::<BTreeSet<_>>();
    let schedule = GraphSchedule::new(graph)?;
    let order = schedule
      .postorder()
      .iter()
      .copied()
      .filter(|node| affected.contains(node))
      .collect_vec();
    Ok(Self {
      moved,
      moved_base: if region.path.contains(&moved) {
        moved
      } else {
        region.target_child
      },
      order,
      edges: incident_edges(&schedule, &affected),
      schedule,
    })
  }

  fn base_of(&self, node: GraphNodeKey) -> GraphNodeKey {
    if node == self.moved { self.moved_base } else { node }
  }

  fn node_states(
    &self,
    graph: &Graph,
    partition: &mut PartitionMarginalSparse,
    before: &Before,
  ) -> Result<BTreeMap<GraphNodeKey, Vec<AsciiChar>>, Report> {
    let base_obs = self
      .order
      .iter()
      .map(|&node| self.base_of(node))
      .map(|base| {
        let obs = partition
          .obs_nodes
          .get(base)
          .cloned()
          .ok_or_else(|| make_internal_report!("Node {base} has no observation"))?;
        Ok((base, obs))
      })
      .collect::<Result<BTreeMap<_, _>, Report>>()?;
    let mut new_states = BTreeMap::new();
    for &node in &self.order {
      let NodeRewrite { states, unknown } = self.node_rewrite(graph, partition, node, before, &new_states)?;
      let base = self.base_of(node);
      let obs = rewritten_obs(
        &base_obs[&base],
        &before.old[&base],
        &states,
        unknown,
        before,
        partition.alphabet.gap(),
      );
      partition.obs_nodes.insert(node, obs);
      if graph.node_parent(node)?.is_none() {
        for (&pos, &state) in izip!(&before.positions, &states) {
          partition.root_sequence[pos] = state;
        }
      }
      new_states.insert(node, states);
    }
    Ok(new_states)
  }

  fn node_rewrite(
    &self,
    graph: &Graph,
    partition: &PartitionMarginalSparse,
    node: GraphNodeKey,
    before: &Before,
    new_states: &BTreeMap<GraphNodeKey, Vec<AsciiChar>>,
  ) -> Result<NodeRewrite, Report> {
    let (unknown_state, gap) = (partition.alphabet.unknown(), partition.alphabet.gap());
    let below = self.schedule.children(node);
    let obs = &partition.obs_nodes;
    let child_non_chars = below.iter().map(|&(child, _)| &obs[&child].non_char).collect_vec();
    let observed_gaps = below
      .iter()
      .map(|&(child, _)| range_difference(&obs[&child].gaps, &obs[&child].unknown))
      .collect_vec();
    let child_gaps = observed_gaps.iter().collect_vec();
    let ranges = compute_node_ranges(&child_non_chars, &child_gaps);
    let consensus_gaps = range_difference(&ranges.non_char, &ranges.unknown);
    let child_states = below
      .iter()
      .map(|&(child, _)| new_states.get(&child).or_else(|| before.old.get(&child)))
      .collect::<Option<Vec<_>>>()
      .ok_or_else(|| make_internal_report!("A child of node {node} has no state at the regrafted sites"))?;
    let own = (node != self.moved).then(|| &before.old[&node]);
    let preferred = graph.node_parent(node)?.and_then(|(above, _)| before.old.get(&above));
    let states = before
      .positions
      .iter()
      .enumerate()
      .map(|(index, &pos)| {
        if range_contains(&ranges.unknown, pos) {
          return unknown_state;
        }
        if range_contains(&consensus_gaps, pos) {
          return gap;
        }
        if let Some(&state) = own.map(|own| &own[index]).filter(|&&state| state != unknown_state) {
          return state;
        }
        let options = child_states
          .iter()
          .map(|states| states[index])
          .filter(|&state| state != unknown_state)
          .collect_vec();
        match preferred
          .map(|states| states[index])
          .filter(|state| options.contains(state))
        {
          Some(state) => state,
          None => options
            .iter()
            .copied()
            .max_by_key(|&state| options.iter().filter(|&&other| other == state).count())
            .unwrap_or(unknown_state),
        }
      })
      .collect();
    Ok(NodeRewrite {
      states,
      unknown: ranges.unknown,
    })
  }

  fn edge_events(
    &self,
    graph: &Graph,
    partition: &mut PartitionMarginalSparse,
    before: &Before,
    new_states: &BTreeMap<GraphNodeKey, Vec<AsciiChar>>,
  ) -> Result<(), Report> {
    let (unknown, gap) = (partition.alphabet.unknown(), partition.alphabet.gap());
    for &edge in &self.edges {
      let (above, below) = graph.edge_endpoints(edge)?;
      let state_of = |node: GraphNodeKey| new_states.get(&node).or_else(|| before.old.get(&node));
      let (Some(above_states), Some(below_states)) = (state_of(above), state_of(below)) else {
        return Err(make_internal_report!(
          "Edge {edge} has an end without state at the regrafted sites"
        ));
      };
      let observed = || {
        izip!(&before.positions, above_states, below_states)
          .map(|(&pos, &from, &to)| (pos, from, to))
          .filter(|&(_, from, to)| from != unknown && to != unknown)
      };
      let previous = partition.obs_edges.get(edge);
      let subs = previous
        .map_or(&[][..], SparseEdgeObs::fitch_subs)
        .iter()
        .filter(|sub| !range_contains(&before.candidates, sub.pos()))
        .cloned()
        .chain(state_subs(observed(), &partition.alphabet, true)?)
        .sorted_by_key(|sub| sub.pos())
        .collect_vec();
      let indels = merge_adjacent(
        previous
          .map_or(&[][..], |obs| obs.indels.as_slice())
          .iter()
          .flat_map(|indel| outside(indel, &before.candidates))
          .chain(state_indels(observed(), gap))
          .sorted_by_key(|indel| indel.range),
      );
      let edge_obs = partition.obs_edges.entry(edge).or_default();
      edge_obs.set_fitch_subs(subs);
      edge_obs.indels = indels;
    }
    Ok(())
  }
}

struct NodeRewrite {
  states: Vec<AsciiChar>,
  unknown: Vec<(usize, usize)>,
}

fn rewritten_obs(
  base_obs: &SparseNodeObs,
  base_states: &[AsciiChar],
  states: &[AsciiChar],
  unknown: Vec<(usize, usize)>,
  before: &Before,
  gap: AsciiChar,
) -> SparseNodeObs {
  let mut composition = base_obs.composition.clone();
  for (&from, &to) in izip!(base_states, states) {
    composition.adjust_count(from, -1);
    composition.adjust_count(to, 1);
  }
  let gap_positions = izip!(&before.positions, states)
    .filter(|&(_, &state)| state == gap)
    .map(|(&pos, _)| (pos, pos + 1))
    .collect_vec();
  let gaps = range_union(&[range_difference(&base_obs.gaps, &before.candidates), gap_positions]);
  let non_char = range_union(&[gaps.clone(), unknown.clone()]);
  SparseNodeObs {
    unknown,
    gaps,
    non_char,
    composition,
    fitch: FitchSeqDistribution::default(),
  }
}

struct Before {
  candidates: Vec<(usize, usize)>,
  positions: Vec<usize>,
  old: BTreeMap<GraphNodeKey, Vec<AsciiChar>>,
}

impl Before {
  fn new(
    part: &SparseReconstruction,
    graph: &Graph,
    schedule: &GraphSchedule<'_>,
    region: &MoveRegion,
  ) -> Result<Self, Report> {
    let states = PathStates::new(&part.partition, schedule)?;
    let candidates = range_union(&[region
      .path_edges
      .iter()
      .map(|&edge| edge_event_ranges(&part.partition, graph, edge))
      .flatten_ok()
      .collect::<Result<Vec<_>, Report>>()?]);
    let old = region
      .involved
      .iter()
      .map(|&node| {
        let states = states_at(&states.node(node), &candidates)
          .into_iter()
          .map(|(_, state)| state)
          .collect_vec();
        (node, states)
      })
      .collect();
    Ok(Self {
      positions: candidates.iter().flat_map(|&(start, end)| start..end).collect(),
      candidates,
      old,
    })
  }
}

struct MoveRegion {
  pruned: GraphEdgeKey,
  subtree_root: GraphNodeKey,
  target_child: GraphNodeKey,
  path: BTreeSet<GraphNodeKey>,
  path_edges: BTreeSet<GraphEdgeKey>,
  involved: BTreeSet<GraphNodeKey>,
}

impl MoveRegion {
  fn new(
    graph: &Graph,
    schedule: &GraphSchedule<'_>,
    pruned: GraphEdgeKey,
    target: GraphEdgeKey,
  ) -> Result<Self, Report> {
    let (parent, subtree_root) = graph.edge_endpoints(pruned)?;
    let (target_parent, target_child) = graph.edge_endpoints(target)?;
    let mut path = path_nodes(graph, parent, target_child)?;
    path.insert(target_parent);
    let parent_children = schedule.children(parent);
    if parent_children.len() == 2
      && let Some((grandparent, _)) = graph.node_parent(parent)?
    {
      path.insert(grandparent);
    }
    let top = path_top(graph, &path, pruned)?;
    let mut path_edges = path
      .iter()
      .filter_map(|&node| graph.node_parent(node).transpose())
      .filter_ok(|(above, _)| path.contains(above))
      .map_ok(|(_, edge)| edge)
      .collect::<Result<BTreeSet<_>, Report>>()?;
    path_edges.extend(parent_children.iter().map(|&(_, edge)| edge));
    let involved = path
      .iter()
      .flat_map(|&node| schedule.children(node))
      .map(|&(child, _)| child)
      .chain(path.iter().copied())
      .chain(graph.node_parent(top)?.map(|(above, _)| above))
      .collect();
    Ok(Self {
      pruned,
      subtree_root,
      target_child,
      path,
      path_edges,
      involved,
    })
  }
}

fn path_top(graph: &Graph, path: &BTreeSet<GraphNodeKey>, pruned: GraphEdgeKey) -> Result<GraphNodeKey, Report> {
  let tops = path
    .iter()
    .copied()
    .map(|node| -> Result<_, Report> { Ok((node, graph.node_parent(node)?)) })
    .filter_ok(|(_, above)| above.is_none_or(|(above, _)| !path.contains(&above)))
    .map_ok(|(node, _)| node)
    .collect::<Result<Vec<_>, Report>>()?;
  match tops.as_slice() {
    &[top] => Ok(top),
    _ => Err(make_internal_report!(
      "The path of the regraft below edge {pruned} has no single top"
    )),
  }
}

pub(crate) fn edge_event_ranges(
  partition: &PartitionMarginalSparse,
  graph: &Graph,
  edge: GraphEdgeKey,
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
    .chain(partition.obs_nodes[&child].unknown.iter().copied())
    .collect_vec();
  Ok(range_union(&[ranges]))
}

fn incident_edges(schedule: &GraphSchedule<'_>, nodes: &BTreeSet<GraphNodeKey>) -> Vec<GraphEdgeKey> {
  nodes
    .iter()
    .flat_map(|&node| schedule.children(node).iter().chain(schedule.parents(node)))
    .map(|&(_, edge)| edge)
    .sorted_unstable()
    .dedup()
    .collect()
}

fn merge_adjacent(indels: impl Iterator<Item = InDel>) -> Vec<InDel> {
  let mut merged: Vec<InDel> = Vec::new();
  for indel in indels {
    match merged.last_mut() {
      Some(last) if last.kind == indel.kind && touches(last, &indel) => {
        last.range.1 = indel.range.1;
        last.seq.extend(indel.seq.iter().copied());
      },
      _ => merged.push(indel),
    }
  }
  merged
}

fn touches(before: &InDel, after: &InDel) -> bool {
  before.range.1 == after.range.0
}

fn split_insertions(indel: InDel, starts: &[usize]) -> Vec<InDel> {
  let (start, end) = indel.range;
  let first = starts.partition_point(|&pos| pos <= start);
  if indel.is_deletion() || starts.get(first).is_none_or(|&pos| pos >= end) {
    return vec![indel];
  }
  std::iter::once(start)
    .chain(starts[first..].iter().copied().take_while(|&pos| pos < end))
    .chain([end])
    .tuple_windows()
    .map(|range| slice_indel(&indel, range))
    .collect()
}

fn outside(indel: &InDel, candidates: &[(usize, usize)]) -> Vec<InDel> {
  range_difference(&[indel.range], candidates)
    .into_iter()
    .map(|range| slice_indel(indel, range))
    .collect()
}

fn slice_indel(indel: &InDel, (start, end): (usize, usize)) -> InDel {
  InDel {
    range: (start, end),
    seq: (&indel.seq[start - indel.range.0..end - indel.range.0]).into(),
    kind: indel.kind,
    split_from: None,
  }
}
