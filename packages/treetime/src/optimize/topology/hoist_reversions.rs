use crate::optimize::topology::new_node_obs::insert_new_node_obs;
use crate::partition::assembly::AlignmentGroup;
use crate::partition::marginal::reconstruction::SparseReconstruction;
use crate::partition::marginal::sparse::alignment_indels::{
  assembled_edge_indels, chain_into_child, store_edge_indels,
};
use crate::seq::indel::InDel;
use crate::seq::mutation::Sub;
use eyre::Report;
use itertools::{Itertools, izip};
use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::node_names::NodeNames;
use treetime_primitives::AsciiChar;
use treetime_utils::cast::ToF64Exact;

#[cfg(test)]
pub(crate) fn count_child_reversions(
  sparse: &[SparseReconstruction],
  parent_edge_key: GraphEdgeKey,
  sibling_edge_key: Option<GraphEdgeKey>,
  child_edge_key: GraphEdgeKey,
) -> usize {
  let parent_subs = parent_subs_for_reversion(sparse, parent_edge_key, sibling_edge_key);
  count_reversions_against_parent(sparse, &parent_subs, child_edge_key)
}

pub(crate) fn parent_subs_for_reversion(
  sparse: &[SparseReconstruction],
  parent_edge_key: GraphEdgeKey,
  sibling_edge_key: Option<GraphEdgeKey>,
) -> Vec<Vec<Sub>> {
  sparse
    .iter()
    .map(|reconstruction| {
      let parent_subs = reconstruction
        .supported_fitch_subs(parent_edge_key)
        .cloned()
        .collect_vec();
      match sibling_edge_key {
        Some(sibling_edge_key) => {
          let sibling_subs = reconstruction
            .supported_fitch_subs(sibling_edge_key)
            .cloned()
            .collect_vec();
          let (augmented, _) = augment_parent_with_sibling(&parent_subs, &sibling_subs);
          augmented
        },
        None => parent_subs,
      }
    })
    .collect()
}

pub(crate) fn count_reversions_against_parent(
  sparse: &[SparseReconstruction],
  parent_subs: &[Vec<Sub>],
  child_edge_key: GraphEdgeKey,
) -> usize {
  izip!(sparse, parent_subs)
    .map(|(reconstruction, p_subs)| {
      if p_subs.is_empty() {
        0
      } else {
        count_reversions_iter(p_subs, reconstruction.supported_fitch_subs(child_edge_key))
      }
    })
    .sum()
}

fn augment_parent_with_sibling(parent_subs: &[Sub], sibling_subs: &[Sub]) -> (Vec<Sub>, BTreeSet<usize>) {
  let parent_positions: BTreeSet<usize> = parent_subs.iter().map(Sub::pos).collect();
  let mut augmented = parent_subs.to_vec();
  let mut sibling_sourced = BTreeSet::new();
  for sibling_sub in sibling_subs {
    if parent_positions.contains(&sibling_sub.pos()) {
      continue;
    }
    let mut inverted = sibling_sub.clone();
    inverted.invert();
    augmented.push(inverted);
    sibling_sourced.insert(sibling_sub.pos());
  }
  augmented.sort_by_key(Sub::pos);
  (augmented, sibling_sourced)
}

pub(crate) fn slide_bifurcating_root_for_child(
  sparse: &mut [SparseReconstruction],
  root_key: GraphNodeKey,
  parent_edge_key: GraphEdgeKey,
  sibling_edge_key: GraphEdgeKey,
  child_edge_key: GraphEdgeKey,
) -> Result<(), Report> {
  for SparseReconstruction { partition, edges, .. } in sparse.iter_mut() {
    let parent_subs = partition
      .obs_edges()
      .get(parent_edge_key)
      .map_or(Vec::new(), |e| e.fitch_subs().to_vec());
    let sibling_subs = partition
      .obs_edges()
      .get(sibling_edge_key)
      .map_or(Vec::new(), |e| e.fitch_subs().to_vec());
    let child_by_pos: BTreeMap<usize, (AsciiChar, AsciiChar)> = partition
      .obs_edges()
      .get(child_edge_key)
      .map_or(Vec::new(), |e| e.fitch_subs().to_vec())
      .iter()
      .map(|c| (c.pos(), (c.reff(), c.qry())))
      .collect();
    let parent_positions: BTreeSet<usize> = parent_subs.iter().map(Sub::pos).collect();

    let mut hoisted_parent = parent_subs;
    let mut remaining_sibling = Vec::new();
    let mut slid_any = false;
    for sibling_sub in sibling_subs {
      let reverted_by_child = child_by_pos
        .get(&sibling_sub.pos())
        .is_some_and(|&(reff, qry)| reff == sibling_sub.reff() && qry == sibling_sub.qry());
      if !parent_positions.contains(&sibling_sub.pos()) && reverted_by_child {
        let pos = sibling_sub.pos();
        partition.root_sequence_mut()[pos] = sibling_sub.qry();
        if let Some(root_obs) = partition.obs_nodes_mut().get_mut(root_key) {
          root_obs.composition.add_sub(&sibling_sub);
        }
        let mut inverted = sibling_sub.clone();
        inverted.invert();
        hoisted_parent.push(inverted);
        slid_any = true;
      } else {
        remaining_sibling.push(sibling_sub);
      }
    }

    if !slid_any {
      continue;
    }
    hoisted_parent.sort_by_key(Sub::pos);
    edges.estimates.remove(parent_edge_key);
    edges.estimates.remove(sibling_edge_key);

    if let Some(sibling_edge) = partition.obs_edges_mut().get_mut(sibling_edge_key) {
      sibling_edge.set_fitch_subs(remaining_sibling);
    }
    partition
      .obs_edges_mut()
      .entry(parent_edge_key)
      .or_default()
      .set_fitch_subs(hoisted_parent);
  }
  Ok(())
}

pub(crate) fn hoist_reverting_child(
  graph: &mut Graph,
  names: &mut NodeNames,
  sparse: &mut [SparseReconstruction],
  alignments: &[AlignmentGroup],
  parent_edge_key: GraphEdgeKey,
  child_edge_key: GraphEdgeKey,
  branch_lengths: &mut EdgeMap<Option<f64>>,
) -> Result<GraphNodeKey, Report> {
  let u_key = graph.get_source_node_key(parent_edge_key)?;

  let mut splits = Vec::with_capacity(sparse.len());
  let mut total_parent_subs = 0_usize;
  let mut total_hoisted_subs = 0_usize;
  for SparseReconstruction { partition, .. } in sparse.iter() {
    let obs_edges = partition.obs_edges();
    let parent_subs = obs_edges
      .get(parent_edge_key)
      .map_or(Vec::new(), |e| e.fitch_subs().to_vec());
    let child_subs = obs_edges
      .get(child_edge_key)
      .map_or(Vec::new(), |e| e.fitch_subs().to_vec());

    total_parent_subs += parent_subs.len();
    let sub_split = split_subs(parent_subs, &child_subs);
    total_hoisted_subs += sub_split.hoisted.len();

    splits.push(sub_split);
  }
  let indel_splits: Vec<IndelSplit> = alignments
    .iter()
    .map(|alignment| {
      Ok(split_indels(
        &assembled_edge_indels(alignment, sparse, parent_edge_key)?,
        &assembled_edge_indels(alignment, sparse, child_edge_key)?,
      ))
    })
    .collect::<Result<_, Report>>()?;

  let bl_uv = branch_lengths[&parent_edge_key].unwrap_or(0.0);
  let bl_vc = branch_lengths[&child_edge_key].unwrap_or(0.0);
  let bl_un = if total_parent_subs > 0 {
    bl_uv * total_hoisted_subs.to_f64_exact() / total_parent_subs.to_f64_exact()
  } else {
    0.0
  };
  let bl_nv = bl_uv - bl_un;
  let bl_nc = bl_nv + bl_vc;

  let n_key = graph.add_node();
  names.name_new_node(n_key);
  let un_edge_key = graph.add_edge(u_key, n_key)?;
  branch_lengths.insert(un_edge_key, Some(bl_un));
  graph.reparent_edge(parent_edge_key, n_key)?;
  graph.reparent_edge(child_edge_key, n_key)?;
  branch_lengths.insert(parent_edge_key, Some(bl_nv));
  branch_lengths.insert(child_edge_key, Some(bl_nc));

  for (SparseReconstruction { partition, edges, .. }, split) in sparse.iter_mut().zip(splits) {
    let estimates = &mut edges.estimates;
    if let (Some(parent_estimate), Some(child_estimate)) =
      (estimates.remove(parent_edge_key), estimates.get(child_edge_key))
    {
      let estimate_split = split_subs(parent_estimate, child_estimate);
      estimates.insert(un_edge_key, estimate_split.hoisted);
      estimates.insert(parent_edge_key, estimate_split.kept);
    }

    let un_edge = partition.obs_edges_mut().entry(un_edge_key).or_default();
    un_edge.set_fitch_subs(split.hoisted);

    let nv_edge = partition.obs_edges_mut().entry(parent_edge_key).or_default();
    nv_edge.set_fitch_subs(split.kept);

    edges.forward.remove(parent_edge_key);
  }
  for (alignment, split) in izip!(alignments, indel_splits) {
    store_edge_indels(alignment, sparse, un_edge_key, &split.hoisted)?;
    store_edge_indels(alignment, sparse, parent_edge_key, &split.kept)?;
    chain_into_child(
      alignment,
      sparse,
      parent_edge_key,
      child_edge_key,
      graph.get_target_node_key(child_edge_key)?,
    )?;
  }
  let child_keys = [
    graph.get_target_node_key(parent_edge_key)?,
    graph.get_target_node_key(child_edge_key)?,
  ];
  insert_new_node_obs(graph, sparse, n_key, un_edge_key, &child_keys)?;

  Ok(n_key)
}

fn split_subs(parent_subs: Vec<Sub>, child_subs: &[Sub]) -> SubSplit {
  let (kept, hoisted) = parent_subs
    .into_iter()
    .partition(|sub| child_subs.binary_search_by_key(&sub.pos(), Sub::pos).is_ok());
  SubSplit { hoisted, kept }
}

struct SubSplit {
  hoisted: Vec<Sub>,
  kept: Vec<Sub>,
}

fn count_reversions_iter<'a>(parent_subs: &[Sub], mut child_subs: impl Iterator<Item = &'a Sub>) -> usize {
  debug_assert!(
    parent_subs.is_sorted_by(|a, b| a.pos() < b.pos()),
    "parent_subs not sorted by unique position"
  );

  let mut count = 0;
  let mut pi = 0;
  let mut next_child = child_subs.next();
  let mut prev_child_pos: Option<usize> = None;
  while pi < parent_subs.len() {
    let Some(cs) = next_child else {
      break;
    };
    debug_assert!(
      prev_child_pos.is_none_or(|prev| prev < cs.pos()),
      "child_subs not sorted by unique position"
    );
    let ps = &parent_subs[pi];
    match ps.pos().cmp(&cs.pos()) {
      Ordering::Less => pi += 1,
      Ordering::Greater => {
        prev_child_pos = Some(cs.pos());
        next_child = child_subs.next();
      },
      Ordering::Equal => {
        if ps.reff() == cs.qry() {
          count += 1;
        }
        pi += 1;
        prev_child_pos = Some(cs.pos());
        next_child = child_subs.next();
      },
    }
  }
  count
}

fn split_indels(parent_indels: &[InDel], child_indels: &[InDel]) -> IndelSplit {
  if indels_interact(parent_indels, child_indels) {
    IndelSplit {
      hoisted: Vec::new(),
      kept: parent_indels.to_vec(),
    }
  } else {
    IndelSplit {
      hoisted: parent_indels.to_vec(),
      kept: Vec::new(),
    }
  }
}

fn indels_interact(parent_indels: &[InDel], child_indels: &[InDel]) -> bool {
  parent_indels.iter().any(|p| {
    child_indels
      .iter()
      .any(|c| ranges_overlap_or_adjacent(p.range, c.range))
  })
}

fn ranges_overlap_or_adjacent((a_lo, a_hi): (usize, usize), (b_lo, b_hi): (usize, usize)) -> bool {
  a_lo <= b_hi && b_lo <= a_hi
}

struct IndelSplit {
  hoisted: Vec<InDel>,
  kept: Vec<InDel>,
}
