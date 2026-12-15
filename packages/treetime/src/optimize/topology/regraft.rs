use crate::branch_lengths::branch_lengths_or_zero;
use crate::optimize::indel::EdgeIndels;
use crate::optimize::params::RegraftSettings;
use crate::partition::marginal::reconstruction::SparseReconstruction;
use crate::partition::marginal::sparse::attach::{edge_event_ranges, states_at};
use crate::partition::marginal::sparse::path_states::PathStates;
use crate::partition::marginal::sparse::regraft_round::{non_overlapping, path_nodes, propose_moves};
use crate::partition::marginal::sparse::walk::{Regraft, WalkParams, apply_regraft};
use crate::partition::set::PartitionSet;
use crate::partition::storage::sparse::{SparseEdgeObs, SparseNodeObs, SparseNodeState};
use crate::seq::indel::{InDel, compute_node_ranges, state_indels};
use crate::seq::mutation::state_subs;
use eyre::Report;
use itertools::{Itertools, izip};
use log::debug;
use std::collections::{BTreeMap, BTreeSet};
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::node_names::NodeNames;
use treetime_graph::schedule::GraphSchedule;
use treetime_primitives::AsciiChar;
use treetime_utils::cast::ToF64Exact;
use treetime_utils::interval::range::range_contains;
use treetime_utils::interval::range_difference::range_difference;
use treetime_utils::interval::range_union::range_union;
use treetime_utils::make_internal_report;

pub(crate) fn regraft_round_in_partitions(
  graph: &mut Graph,
  partitions: &mut PartitionSet,
  indels: &EdgeIndels,
  settings: RegraftSettings,
  branch_lengths: &mut EdgeMap<Option<f64>>,
  names: &mut NodeNames,
) -> Result<RegraftRound, Report> {
  let RegraftSettings {
    max_radius,
    drop,
    optimize,
    min_gain,
  } = settings;
  let mut lengths = branch_lengths_or_zero(branch_lengths);
  let params = WalkParams {
    max_radius,
    drop,
    optimize,
  };
  let chosen = non_overlapping(
    graph,
    propose_moves(partitions.sparse_mut(), graph, &lengths, params, min_gain)?,
  )?;
  let n_nodes = graph.num_nodes();
  let sites = partitions.total_length().to_f64_exact();
  let mut changed = BTreeSet::new();
  let mut round = RegraftRound {
    proposed: chosen.len(),
    moves: 0,
    gain: 0.0,
  };
  for regraft_move in &chosen {
    let near = incident_edges(graph, &regraft_move.footprint)?;
    let indel_before = indels.edges_log_lh(partitions, &near, |edge| lengths.get(edge).copied(), sites)?;
    let undo = regraft_in_partitions(
      graph,
      partitions.sparse_mut(),
      &mut lengths,
      regraft_move.pruned,
      &regraft_move.regraft,
    )?;
    let near = near.into_iter().chain(undo.edges()).unique().collect_vec();
    let indel_after = indels.edges_log_lh(partitions, &near, |edge| lengths.get(edge).copied(), sites)?;
    let gain = regraft_move.gain + indel_after - indel_before;
    debug!(
      "Regraft below edge {}: sequence gain {}, indel log-likelihood {indel_before} -> {indel_after}",
      regraft_move.pruned, regraft_move.gain
    );
    if gain > min_gain {
      round.moves += 1;
      round.gain += gain;
      changed.extend(undo.edges());
    } else {
      undo.restore(graph, partitions.sparse_mut(), &mut lengths);
    }
  }
  for node in graph
    .get_nodes()
    .map(|node| node.key())
    .filter(|node| node.as_usize() >= n_nodes)
  {
    names.name_new_node(node);
  }
  for edge in changed {
    branch_lengths.insert(edge, lengths.get(edge).copied());
  }
  Ok(round)
}

pub(crate) struct RegraftRound {
  pub(crate) proposed: usize,
  pub(crate) moves: usize,
  pub(crate) gain: f64,
}

#[cfg(test)]
pub(crate) fn regraft_moves_in_partitions(
  graph: &mut Graph,
  sparse: &mut [SparseReconstruction],
  branch_lengths: &mut EdgeMap<f64>,
  moves: &[crate::partition::marginal::sparse::regraft_round::RegraftMove],
) -> Result<(), Report> {
  for regraft_move in moves {
    regraft_in_partitions(
      graph,
      sparse,
      branch_lengths,
      regraft_move.pruned,
      &regraft_move.regraft,
    )?;
  }
  Ok(())
}

pub(crate) fn regraft_in_partitions(
  graph: &mut Graph,
  sparse: &mut [SparseReconstruction],
  branch_lengths: &mut EdgeMap<f64>,
  pruned: GraphEdgeKey,
  regraft: &Regraft,
) -> Result<RegraftUndo, Report> {
  let mut undo = RegraftUndo {
    graph: graph.clone(),
    lengths: branch_lengths.clone(),
    nodes: vec![],
    edges: vec![],
    states: vec![],
  };
  let (parent, subtree_root) = graph.edge_endpoints(pruned)?;
  let (target_parent, target_child) = graph.edge_endpoints(regraft.edge)?;
  let (mut path, _) = path_nodes(graph, parent, target_child)?;
  path.insert(target_parent);
  let parent_children = children(graph, parent)?;
  if parent_children.len() == 2
    && let Some((grandparent, _)) = graph.node_parent(parent)?
  {
    path.insert(grandparent);
  }
  let tops = path
    .iter()
    .copied()
    .map(|node| -> Result<_, Report> { Ok((node, graph.node_parent(node)?)) })
    .filter_ok(|(_, above)| above.is_none_or(|(above, _)| !path.contains(&above)))
    .map_ok(|(node, _)| node)
    .collect::<Result<Vec<_>, Report>>()?;
  let &[top] = tops.as_slice() else {
    return Err(make_internal_report!(
      "The path of the regraft below edge {pruned} has no single top"
    ));
  };
  let mut path_edges = path
    .iter()
    .filter_map(|&node| graph.node_parent(node).transpose())
    .map_ok(|(above, edge)| (above, edge))
    .filter_ok(|(above, _)| path.contains(above))
    .map_ok(|(_, edge)| edge)
    .collect::<Result<BTreeSet<_>, Report>>()?;
  path_edges.extend(parent_children.iter().map(|&(_, edge)| edge));
  let involved = path
    .iter()
    .map(|&node| children(graph, node))
    .flatten_ok()
    .map_ok(|(child, _)| child)
    .chain(path.iter().copied().map(Ok))
    .chain(graph.node_parent(top)?.map(|(above, _)| Ok(above)))
    .collect::<Result<BTreeSet<_>, Report>>()?;

  let schedule = GraphSchedule::new(graph)?;
  let before = sparse
    .iter()
    .map(|part| {
      let states = PathStates::new(&part.partition, &schedule, &part.node_states)?;
      let candidates = range_union(&[path_edges
        .iter()
        .map(|&edge| edge_event_ranges(&part.partition, graph, edge))
        .flatten_ok()
        .collect::<Result<Vec<_>, Report>>()?]);
      let old = involved
        .iter()
        .map(|&node| {
          (
            node,
            states_at(&states.node(node), &candidates)
              .into_iter()
              .map(|(_, state)| state)
              .collect_vec(),
          )
        })
        .collect::<BTreeMap<_, _>>();
      Ok(Before { candidates, old })
    })
    .collect::<Result<Vec<_>, Report>>()?;

  apply_regraft(graph, branch_lengths, pruned, regraft)?;
  let (moved, _) = graph
    .node_parent(subtree_root)?
    .ok_or_else(|| make_internal_report!("The regrafted subtree below edge {pruned} has no parent"))?;
  let schedule = GraphSchedule::new(graph)?;
  let affected = path
    .iter()
    .copied()
    .chain([moved])
    .filter(|&node| !graph.is_leaf(node))
    .collect::<BTreeSet<_>>();
  let order = schedule
    .postorder()
    .iter()
    .copied()
    .filter(|node| affected.contains(node))
    .collect_vec();
  let base_of = |node: GraphNodeKey| {
    if node == moved && !path.contains(&node) {
      target_child
    } else {
      node
    }
  };
  let edges = incident_edges(graph, &affected)?;

  for (index, (part, Before { candidates, old })) in izip!(sparse.iter_mut(), before).enumerate() {
    if !part.node_states.contains_key(moved) {
      part.node_states.insert(moved, SparseNodeState::empty());
      undo.states.push((index, moved));
    }
    let positions = candidates.iter().flat_map(|&(start, end)| start..end).collect_vec();
    let alphabet = part.partition.alphabet.clone();
    let (unknown_state, gap) = (alphabet.unknown(), alphabet.gap());
    let base_obs = order
      .iter()
      .map(|&node| base_of(node))
      .map(|base| {
        Ok((
          base,
          part
            .partition
            .obs_nodes
            .get(base)
            .cloned()
            .ok_or_else(|| make_internal_report!("Node {base} has no observation"))?,
        ))
      })
      .collect::<Result<BTreeMap<_, _>, Report>>()?;
    let mut new_states: BTreeMap<GraphNodeKey, Vec<AsciiChar>> = BTreeMap::new();
    for &node in &order {
      let below = children(graph, node)?;
      let obs = &part.partition.obs_nodes;
      let child_non_chars = below.iter().map(|&(child, _)| &obs[&child].non_char).collect_vec();
      let child_gaps = below.iter().map(|&(child, _)| &obs[&child].gaps).collect_vec();
      let ranges = compute_node_ranges(&child_non_chars, &child_gaps);
      let unknown = ranges.unknown;
      let consensus_gaps = range_difference(&ranges.non_char, &unknown);
      let child_states = below
        .iter()
        .map(|&(child, _)| new_states.get(&child).or_else(|| old.get(&child)))
        .collect::<Option<Vec<_>>>()
        .ok_or_else(|| make_internal_report!("A child of node {node} has no state at the regrafted sites"))?;
      let own = (node != moved).then(|| &old[&node]);
      let preferred = graph.node_parent(node)?.and_then(|(above, _)| old.get(&above));
      let states = positions
        .iter()
        .enumerate()
        .map(|(index, &pos)| {
          if range_contains(&unknown, pos) {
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
        .collect_vec();

      let base = &old[&base_of(node)];
      let base_obs = &base_obs[&base_of(node)];
      let mut composition = base_obs.composition.clone();
      for (&from, &to) in izip!(base, &states) {
        composition.adjust_count(from, -1);
        composition.adjust_count(to, 1);
      }
      let gap_positions = izip!(&positions, &states)
        .filter(|&(_, &state)| state == gap)
        .map(|(&pos, _)| (pos, pos + 1))
        .collect_vec();
      let gaps = range_union(&[range_difference(&base_obs.gaps, &candidates), gap_positions]);
      let non_char = range_union(&[gaps.clone(), unknown.clone()]);
      let fitch = base_obs.fitch.clone();
      let previous = part.partition.obs_nodes.insert(
        node,
        SparseNodeObs {
          unknown,
          gaps,
          non_char,
          composition,
          fitch,
        },
      );
      undo.nodes.push((index, node, previous));
      new_states.insert(node, states);
    }

    for &edge in &edges {
      let (above, below) = graph.edge_endpoints(edge)?;
      let state_of = |node: GraphNodeKey| new_states.get(&node).or_else(|| old.get(&node));
      let (Some(above_states), Some(below_states)) = (state_of(above), state_of(below)) else {
        return Err(make_internal_report!(
          "Edge {edge} has an end without state at the regrafted sites"
        ));
      };
      let triples = || izip!(&positions, above_states, below_states).map(|(&pos, &from, &to)| (pos, from, to));
      let kept = part.partition.obs_edges.get(edge).cloned();
      let previous = kept.clone().unwrap_or_default();
      undo.edges.push((index, edge, kept));
      let subs = previous
        .fitch_subs()
        .iter()
        .filter(|sub| !range_contains(&candidates, sub.pos()))
        .cloned()
        .chain(state_subs(triples(), &alphabet, true)?)
        .sorted_by_key(|sub| sub.pos())
        .collect_vec();
      let indels = merge_adjacent(
        previous
          .indels
          .iter()
          .flat_map(|indel| outside(indel, &candidates))
          .chain(state_indels(triples(), gap))
          .sorted_by_key(|indel| indel.range),
      );
      let edge_obs = part.partition.obs_edges.entry(edge).or_default();
      edge_obs.set_fitch_subs(subs);
      edge_obs.indels = indels;
      part.edges.estimates.remove(edge);
    }
  }
  Ok(undo)
}

pub(crate) struct RegraftUndo {
  graph: Graph,
  lengths: EdgeMap<f64>,
  nodes: Vec<(usize, GraphNodeKey, Option<SparseNodeObs>)>,
  edges: Vec<(usize, GraphEdgeKey, Option<SparseEdgeObs>)>,
  states: Vec<(usize, GraphNodeKey)>,
}

impl RegraftUndo {
  fn edges(&self) -> impl Iterator<Item = GraphEdgeKey> + '_ {
    self.edges.iter().map(|&(_, edge, _)| edge)
  }

  pub(crate) fn restore(
    self,
    graph: &mut Graph,
    sparse: &mut [SparseReconstruction],
    branch_lengths: &mut EdgeMap<f64>,
  ) {
    *graph = self.graph;
    *branch_lengths = self.lengths;
    for (index, node, previous) in self.nodes {
      let obs = &mut sparse[index].partition.obs_nodes;
      match previous {
        Some(previous) => obs.insert(node, previous),
        None => obs.remove(node),
      };
    }
    for (index, edge, previous) in self.edges {
      let part = &mut sparse[index];
      part.edges.estimates.remove(edge);
      match previous {
        Some(previous) => part.partition.obs_edges.insert(edge, previous),
        None => part.partition.obs_edges.remove(edge),
      };
    }
    for (index, node) in self.states {
      sparse[index].node_states.remove(node);
    }
  }
}

struct Before {
  candidates: Vec<(usize, usize)>,
  old: BTreeMap<GraphNodeKey, Vec<AsciiChar>>,
}

fn incident_edges(graph: &Graph, nodes: &BTreeSet<GraphNodeKey>) -> Result<Vec<GraphEdgeKey>, Report> {
  nodes
    .iter()
    .map(|&node| {
      let below = children(graph, node)?.into_iter().map(|(_, edge)| edge);
      let above = graph.node_parent(node)?.map(|(_, edge)| edge);
      Ok(below.chain(above).collect_vec())
    })
    .flatten_ok()
    .collect::<Result<BTreeSet<_>, Report>>()
    .map(|edges| edges.into_iter().collect())
}

fn merge_adjacent(indels: impl Iterator<Item = InDel>) -> Vec<InDel> {
  let mut merged: Vec<InDel> = Vec::new();
  for indel in indels {
    match merged.last_mut() {
      Some(last) if last.kind == indel.kind && touches(last, &indel) => {
        last.range.1 = indel.range.1;
        last.seq.extend(indel.seq.iter().copied());
        last.split_from = None;
      },
      _ => merged.push(indel),
    }
  }
  merged
}

fn touches(before: &InDel, after: &InDel) -> bool {
  before.range.1 == after.range.0
}

fn outside(indel: &InDel, candidates: &[(usize, usize)]) -> Vec<InDel> {
  let kept = range_difference(&[indel.range], candidates);
  if kept == [indel.range] {
    return vec![indel.clone()];
  }
  kept
    .into_iter()
    .map(|(start, end)| InDel {
      range: (start, end),
      seq: indel.seq[start - indel.range.0..end - indel.range.0]
        .iter()
        .copied()
        .collect(),
      kind: indel.kind,
      split_from: None,
    })
    .collect()
}

fn children(graph: &Graph, node: GraphNodeKey) -> Result<Vec<(GraphNodeKey, GraphEdgeKey)>, Report> {
  let node = graph
    .get_node(node)
    .ok_or_else(|| make_internal_report!("Node {node} is not in the graph"))?;
  Ok(graph.children_keys_of(node).collect())
}
