use crate::make_internal_report;
use crate::optimize::indel::IndelPolicy;
use crate::optimize::params::TopologyOps;
use crate::optimize::topology::collapse::collapse_edge;
use crate::optimize::topology::hoist_reversions::{
  count_reversions_against_parent, hoist_reverting_child, parent_subs_for_reversion, slide_bifurcating_root_for_child,
};
use crate::optimize::topology::merge_shared_mutations::{MergeLedger, merge_single_polytomy};
use crate::optimize::topology::polytomy_nodes::find_polytomy_nodes;
use crate::partition::assembly::AlignmentGroup;
use crate::partition::marginal::reconstruction::SparseReconstruction;
use crate::partition::marginal::sparse::alignment_indels::sparse_alignment_groups;
use eyre::Report;
use log::debug;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::node_names::NodeNames;

pub(crate) fn resolve_polytomies(
  graph: &mut Graph,
  names: &mut NodeNames,
  sparse: &mut [SparseReconstruction],
  topology_ops: TopologyOps,
  branch_lengths: &mut EdgeMap<Option<f64>>,
  ledger: &mut MergeLedger,
) -> Result<usize, Report> {
  if sparse.is_empty() || !(topology_ops.merge_siblings || topology_ops.flip_parent_child) {
    return Ok(0);
  }

  let groups = sparse_alignment_groups(sparse)?;
  let mut total_changed = 0;
  loop {
    let polytomy_keys = find_polytomy_nodes(graph);
    let mut round_changed = 0;
    for node_key in polytomy_keys {
      if resolve_one(
        graph,
        names,
        sparse,
        &groups,
        node_key,
        topology_ops,
        branch_lengths,
        ledger,
      )? {
        round_changed += 1;
      }
    }
    if round_changed == 0 {
      break;
    }
    total_changed += round_changed;
  }

  if total_changed > 0 {
    debug!("Resolved {total_changed} polytomies via merge/hoist/retire");
  }

  Ok(total_changed)
}

#[expect(
  clippy::too_many_arguments,
  reason = "the graph, names, data and lengths of one cleanup are separate borrows"
)]
fn resolve_one(
  graph: &mut Graph,
  names: &mut NodeNames,
  sparse: &mut [SparseReconstruction],
  groups: &[AlignmentGroup],
  node_key: GraphNodeKey,
  topology_ops: TopologyOps,
  branch_lengths: &mut EdgeMap<Option<f64>>,
  ledger: &mut MergeLedger,
) -> Result<bool, Report> {
  let mut created_helpers: Vec<GraphNodeKey> = Vec::new();
  let mut any_changed = false;
  loop {
    let merged = if topology_ops.merge_siblings {
      let new_helpers = merge_single_polytomy(graph, names, sparse, groups, node_key, branch_lengths, ledger)?;
      let changed = !new_helpers.is_empty();
      created_helpers.extend(new_helpers);
      changed
    } else {
      false
    };
    let hoisted = if topology_ops.flip_parent_child {
      if let Some(helper_key) =
        try_hoist_reverting_child(graph, names, sparse, groups, node_key, branch_lengths, ledger)?
      {
        created_helpers.push(helper_key);
        true
      } else {
        false
      }
    } else {
      false
    };
    let retired = retire_created_helpers(graph, sparse, groups, &mut created_helpers, branch_lengths, ledger)?;

    if !(merged || hoisted || retired) {
      break;
    }
    any_changed = true;
    if graph.get_node(node_key).is_none() {
      break;
    }
  }

  Ok(any_changed)
}

fn try_hoist_reverting_child(
  graph: &mut Graph,
  names: &mut NodeNames,
  sparse: &mut [SparseReconstruction],
  groups: &[AlignmentGroup],
  node_key: GraphNodeKey,
  branch_lengths: &mut EdgeMap<Option<f64>>,
  ledger: &mut MergeLedger,
) -> Result<Option<GraphNodeKey>, Report> {
  let Some(parent_edge_key) = single_inbound_edge(graph, node_key) else {
    return Ok(None);
  };
  let degree_out = graph.get_node(node_key).map_or(0, |node| node.degree_out());
  if degree_out < 2 {
    return Ok(None);
  }
  let root_and_sibling = bifurcating_root_sibling_edge(graph, parent_edge_key)?;
  let sibling_edge_key = root_and_sibling.map(|(_, sibling_edge_key)| sibling_edge_key);
  let Some(child_edge_key) = best_reverting_child(graph, sparse, node_key, parent_edge_key, sibling_edge_key) else {
    return Ok(None);
  };
  if let Some((root_key, sibling_edge_key)) = root_and_sibling {
    slide_bifurcating_root_for_child(sparse, root_key, parent_edge_key, sibling_edge_key, child_edge_key)?;
  }
  let helper_key = hoist_reverting_child(
    graph,
    names,
    sparse,
    groups,
    parent_edge_key,
    child_edge_key,
    branch_lengths,
  )?;
  if graph.get_node(node_key).is_some_and(|node| node.degree_out() == 1) {
    collapse_edge(graph, sparse, groups, parent_edge_key, branch_lengths)?;
    ledger.forget_helper(node_key);
  }
  Ok(Some(helper_key))
}

fn bifurcating_root_sibling_edge(
  graph: &Graph,
  parent_edge_key: GraphEdgeKey,
) -> Result<Option<(GraphNodeKey, GraphEdgeKey)>, Report> {
  let root_key = graph.get_source_node_key(parent_edge_key)?;
  let root = graph
    .get_node(root_key)
    .ok_or_else(|| make_internal_report!("Node {root_key} not found"))?;
  if !root.is_root() || root.degree_out() != 2 {
    return Ok(None);
  }
  let sibling_edge_key = root
    .outbound()
    .iter()
    .copied()
    .find(|&edge_key| edge_key != parent_edge_key);
  Ok(sibling_edge_key.map(|sibling_edge_key| (root_key, sibling_edge_key)))
}

fn best_reverting_child(
  graph: &Graph,
  sparse: &[SparseReconstruction],
  node_key: GraphNodeKey,
  parent_edge_key: GraphEdgeKey,
  sibling_edge_key: Option<GraphEdgeKey>,
) -> Option<GraphEdgeKey> {
  let parent_subs = parent_subs_for_reversion(sparse, parent_edge_key, sibling_edge_key);
  if parent_subs.iter().all(Vec::is_empty) {
    return None;
  }

  let child_edges = graph.get_node(node_key)?.outbound();
  let mut best: Option<(usize, GraphEdgeKey)> = None;
  for &child_edge_key in child_edges {
    let reversions = count_reversions_against_parent(sparse, &parent_subs, child_edge_key);
    if reversions == 0 {
      continue;
    }
    let better = match best {
      Some((best_reversions, best_key)) => {
        best_reversions > reversions || (best_reversions == reversions && best_key <= child_edge_key)
      },
      None => false,
    };
    if !better {
      best = Some((reversions, child_edge_key));
    }
  }

  best.map(|(_, key)| key)
}

fn retire_created_helpers(
  graph: &mut Graph,
  sparse: &mut [SparseReconstruction],
  groups: &[AlignmentGroup],
  created_helpers: &mut Vec<GraphNodeKey>,
  branch_lengths: &mut EdgeMap<Option<f64>>,
  ledger: &mut MergeLedger,
) -> Result<bool, Report> {
  if created_helpers.is_empty() {
    return Ok(false);
  }
  let mut retired = false;
  loop {
    let candidate = created_helpers
      .iter()
      .copied()
      .filter_map(|helper_key| {
        let node = graph.get_node(helper_key)?;
        if node.is_leaf() {
          return None;
        }
        node
          .inbound()
          .iter()
          .copied()
          .filter(|&edge_key| {
            sparse.iter().all(
              |reconstruction| match reconstruction.partition.obs_edges().get(edge_key) {
                Some(edge_data) => {
                  edge_data.fitch_subs().is_empty()
                    && (ledger.indel_policy() == IndelPolicy::Exclude || edge_data.indels.is_empty())
                },
                None => true,
              },
            )
          })
          .min()
          .map(|edge_key| (edge_key, helper_key))
      })
      .min_by_key(|&(edge_key, _)| edge_key);

    match candidate {
      Some((edge_key, helper_key)) => {
        ledger.reject_retired_helper(graph, helper_key)?;
        collapse_edge(graph, sparse, groups, edge_key, branch_lengths)?;
        created_helpers.retain(|&key| key != helper_key);
        retired = true;
      },
      None => break,
    }
  }
  Ok(retired)
}

fn single_inbound_edge(graph: &Graph, node_key: GraphNodeKey) -> Option<GraphEdgeKey> {
  let node = graph.get_node(node_key)?;
  match node.inbound() {
    [edge_key] => Some(*edge_key),
    _ => None,
  }
}
