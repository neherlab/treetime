//! Scores of the places where a pruned subtree can be inserted again, walking outward from where it was pruned.
//!
//! Pruning the subtree below edge `e = (p → s)` removes `p` and joins its parent `g` and its other child `c` by one
//! edge. The walk goes two ways from that joined edge: down into the subtree of `c`, and up through `g`, from where
//! it turns down into every other subtree it passes. It carries the message of the part of the pruned tree it has
//! left behind and combines it at each node with the stored messages of the subtrees it does not enter, so that
//! every message it uses describes the pruned tree, never the subtree `e`. At each edge, the insertion of the subtree
//! at the midpoint is scored by `fn insertion_log_lh()`; the subtree keeps its pendant length. The best places, and
//! the place the subtree was pruned from, are then scored again at the lengths that maximise their likelihood.

#![cfg_attr(
  not(test),
  expect(
    dead_code,
    reason = "the native tree search is the intended caller; until then only the tests use it"
  )
)]

use crate::make_internal_report;
use crate::partition::marginal::reconstruction::SparseReconstruction;
use crate::partition::marginal::sparse::attach::{
  AttachLengths, Insertion, KeyedMessage, combine_keyed, edge_key_changes, insertion_log_lh, merge_changes,
  optimize_insertion, outside_message, propagator,
};
use crate::partition::marginal::sparse::message::propagate_raw;
use crate::partition::storage::sparse::SparseSeqDistribution;
use eyre::Report;
use itertools::Itertools;
use ndarray::Array2;
use std::sync::Arc;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_primitives::Seq;

/// Limits of the walk: it enters no edge further than `max_radius` edges from the joined edge, and does not go past
/// an edge that scores more than `drop` below the best score so far. The `optimize` best places are optimised.
#[derive(Clone, Copy, Debug)]
pub(crate) struct WalkParams {
  pub(crate) max_radius: usize,
  pub(crate) drop: f64,
  pub(crate) optimize: usize,
}

/// The log-likelihood of the tree with the pruned subtree inserted into `edge`, at `radius` edges from the joined
/// edge, at `lengths`. The joined edge is reported as the edge into the pruned node's other child, at radius 0, and
/// is scored at the place the subtree was pruned from, so its score is the log-likelihood of the tree.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Regraft {
  pub(crate) edge: GraphEdgeKey,
  pub(crate) radius: usize,
  pub(crate) lengths: AttachLengths,
  pub(crate) log_lh: f64,
}

/// The scores of a walk: every place at the midpoint of its edge (and the place of the pruned subtree at its own
/// lengths), and, at optimised lengths, the place of the pruned subtree followed by the best other places
pub(crate) struct WalkScores {
  pub(crate) regrafts: Vec<Regraft>,
  pub(crate) optimized: Vec<Regraft>,
}

/// An owned `KeyedMessage`: a message the walk carries to the node it reaches, or keeps for a candidate place
struct Carried {
  message: SparseSeqDistribution,
  key: Arc<Seq>,
  changes: Vec<usize>,
  no_data: Vec<(usize, usize)>,
}

impl Carried {
  fn of(keyed: KeyedMessage<'_>) -> Self {
    Self {
      message: keyed.message.clone(),
      key: Arc::clone(keyed.key),
      changes: keyed.changes.to_vec(),
      no_data: keyed.no_data.to_vec(),
    }
  }

  fn keyed(&self) -> KeyedMessage<'_> {
    KeyedMessage {
      message: &self.message,
      key: &self.key,
      changes: &self.changes,
      no_data: &self.no_data,
    }
  }
}

/// A place to optimise: the edge's child end `frame`, the messages from both ends, and the positions where the keys
/// of the subtree root and of `frame` can differ
struct Candidate {
  regraft: Regraft,
  frame: GraphNodeKey,
  outside: Carried,
  below: Carried,
  to_frame: Vec<usize>,
}

/// An insertion as the walk scores it
struct Place<'m> {
  edge: GraphEdgeKey,
  radius: usize,
  frame: GraphNodeKey,
  outside: KeyedMessage<'m>,
  below: KeyedMessage<'m>,
  to_frame: &'m [usize],
  lengths: AttachLengths,
}

/// The neighbourhood of a pruned subtree: the edge `pruned` from `parent` into `subtree_root`, the edge `above` from
/// `grandparent` into `parent`, and the edge from `parent` into its only other child `sibling`
#[derive(Clone, Copy, Debug)]
struct PrunedSite {
  pruned: GraphEdgeKey,
  subtree_root: GraphNodeKey,
  parent: GraphNodeKey,
  grandparent: GraphNodeKey,
  above_edge: GraphEdgeKey,
  sibling: GraphNodeKey,
  sibling_edge: GraphEdgeKey,
}

impl PrunedSite {
  /// The parent of the subtree must have one other child and must not be the root
  fn new(graph: &Graph, pruned: GraphEdgeKey) -> Result<Self, Report> {
    let (parent, subtree_root) = graph.edge_endpoints(pruned)?;
    let (grandparent, above_edge) = graph
      .node_parent(parent)?
      .ok_or_else(|| make_internal_report!("The subtree below edge {pruned} hangs from the root"))?;
    let Ok((sibling, sibling_edge)) = children(graph, parent)?
      .into_iter()
      .filter(|&(child, _)| child != subtree_root)
      .exactly_one()
    else {
      return Err(make_internal_report!(
        "The parent of the subtree below edge {pruned} has more than one other child"
      ));
    };
    Ok(Self {
      pruned,
      subtree_root,
      parent,
      grandparent,
      above_edge,
      sibling,
      sibling_edge,
    })
  }
}

/// Scores of the insertions of the subtree below `pruned` into the edges of the tree without it, within `params`.
/// The pruned subtree's parent must have one other child and must not be the root.
pub(crate) fn regraft_scores(
  reconstruction: &SparseReconstruction,
  graph: &Graph,
  branch_lengths: &EdgeMap<f64>,
  pruned: GraphEdgeKey,
  params: WalkParams,
) -> Result<WalkScores, Report> {
  let walk = Walk::new(reconstruction, graph, branch_lengths, pruned, params)?;
  let site = walk.site;
  let mut found = Found {
    regrafts: vec![],
    best: f64::NEG_INFINITY,
    candidates: vec![],
    keep: params.optimize,
  };
  let backward = &reconstruction.edges.backward;
  let (above, sibling) = (&backward[&site.above_edge], &backward[&site.sibling_edge]);
  let joined_changes = merge_changes(&[&walk.changes(site.above_edge)?, &walk.changes(site.sibling_edge)?]);
  let to_sibling = merge_changes(&[&walk.changes(pruned)?, &walk.changes(site.sibling_edge)?]);
  let outside = outside_message(reconstruction, graph, site.above_edge)?;
  let outside = KeyedMessage {
    message: &outside,
    key: walk.sequence(site.grandparent),
    changes: &joined_changes,
    no_data: &above.child_no_data,
  };
  let below = KeyedMessage {
    message: &sibling.msg_to_parent,
    key: walk.sequence(site.sibling),
    changes: &[],
    no_data: &sibling.child_no_data,
  };
  let (to_parent, to_child) = (walk.length(site.above_edge)?, walk.length(site.sibling_edge)?);
  let home = Place {
    edge: site.sibling_edge,
    radius: 0,
    frame: site.sibling,
    outside,
    below,
    to_frame: &to_sibling,
    lengths: AttachLengths {
      to_parent,
      to_child,
      to_subtree: walk.length(pruned)?,
    },
  };
  walk.score(&home, &mut found)?;
  let home = Candidate {
    regraft: found.regrafts[0],
    frame: home.frame,
    outside: Carried::of(home.outside),
    below: Carried::of(home.below),
    to_frame: to_sibling.clone(),
  };

  let down = Carried {
    message: propagate_raw(&walk.down(to_parent + to_child), outside.message),
    ..Carried::of(outside)
  };
  walk.descend(site.sibling, &down, &to_sibling, 1, &mut found)?;

  let up = Carried {
    message: propagate_raw(&walk.up(to_parent + to_child), below.message),
    changes: joined_changes.clone(),
    ..Carried::of(below)
  };
  let to_grandparent = merge_changes(&[&walk.changes(pruned)?, &walk.changes(site.above_edge)?]);
  walk.ascend(site.grandparent, site.parent, &up, &to_grandparent, 1, &mut found)?;

  let optimized = std::iter::once(&home)
    .chain(found.candidates.iter().filter(|candidate| candidate.regraft.radius > 0))
    .map(|candidate| walk.optimize(candidate))
    .collect::<Result<Vec<_>, Report>>()?;
  Ok(WalkScores {
    regrafts: found.regrafts,
    optimized,
  })
}

/// Move the subtree below `pruned` to the place of `regraft`, at its lengths. Its parent leaves its place: the edge
/// into the parent's other child joins the parent's parent and that child at the summed length, the edge into the
/// parent moves to the parent end of the target edge, and the target edge hangs from the parent. No node or edge is
/// created or removed, and the parent's parent and other child must be as the walk found them.
pub(crate) fn apply_regraft(
  graph: &mut Graph,
  branch_lengths: &mut EdgeMap<f64>,
  pruned: GraphEdgeKey,
  regraft: &Regraft,
) -> Result<(), Report> {
  let site = PrunedSite::new(graph, pruned)?;
  let AttachLengths {
    to_parent,
    to_child,
    to_subtree,
  } = regraft.lengths;
  if regraft.edge == site.sibling_edge {
    branch_lengths.insert(site.above_edge, to_parent);
    branch_lengths.insert(site.sibling_edge, to_child);
  } else {
    let joined = edge_length(branch_lengths, site.above_edge)? + edge_length(branch_lengths, site.sibling_edge)?;
    let (target_parent, _) = graph.edge_endpoints(regraft.edge)?;
    graph.reparent_edge(site.sibling_edge, site.grandparent)?;
    graph.reparent_edge(site.above_edge, target_parent)?;
    graph.reparent_edge(regraft.edge, site.parent)?;
    graph.build()?;
    branch_lengths.insert(site.sibling_edge, joined);
    branch_lengths.insert(site.above_edge, to_parent);
    branch_lengths.insert(regraft.edge, to_child);
  }
  branch_lengths.insert(pruned, to_subtree);
  Ok(())
}

/// The scores found so far, the best of them, and the best `keep` places with their messages
struct Found {
  regrafts: Vec<Regraft>,
  best: f64,
  candidates: Vec<Candidate>,
  keep: usize,
}

impl Found {
  fn push(&mut self, place: &Place<'_>, regraft: Regraft, carry: impl FnOnce() -> Candidate) {
    self.best = self.best.max(regraft.log_lh);
    self.regrafts.push(regraft);
    if place.radius == 0 || self.keep == 0 {
      return;
    }
    let rank = self
      .candidates
      .partition_point(|candidate| candidate.regraft.log_lh >= regraft.log_lh);
    if rank < self.keep {
      self.candidates.insert(rank, carry());
      self.candidates.truncate(self.keep);
    }
  }
}

struct Walk<'a> {
  reconstruction: &'a SparseReconstruction,
  graph: &'a Graph,
  branch_lengths: &'a EdgeMap<f64>,
  params: WalkParams,
  site: PrunedSite,
}

impl<'a> Walk<'a> {
  fn new(
    reconstruction: &'a SparseReconstruction,
    graph: &'a Graph,
    branch_lengths: &'a EdgeMap<f64>,
    pruned: GraphEdgeKey,
    params: WalkParams,
  ) -> Result<Self, Report> {
    Ok(Self {
      reconstruction,
      graph,
      branch_lengths,
      params,
      site: PrunedSite::new(graph, pruned)?,
    })
  }

  /// Walk into the subtree of `node`, carrying `incoming`: the message of the rest of the pruned tree, arrived at
  /// `node`. `to_node` lists the positions where the keys of the subtree root and of `node` can differ.
  fn descend(
    &self,
    node: GraphNodeKey,
    incoming: &Carried,
    to_node: &[usize],
    radius: usize,
    found: &mut Found,
  ) -> Result<(), Report> {
    if radius > self.params.max_radius {
      return Ok(());
    }
    let children = children(self.graph, node)?;
    for &(child, edge) in &children {
      let others = children
        .iter()
        .filter(|&&(other, _)| other != child)
        .copied()
        .collect_vec();
      let behind = self.combine(node, &[incoming], &others, false)?;
      self.score_and_continue(node, (child, edge), &behind, to_node, radius, found)?;
    }
    Ok(())
  }

  /// Walk up from `node`, carrying `up`: the message of the part of the pruned tree below `node` that the walk came
  /// from, through its child `from`, arrived at `node`. From every node it passes, the walk also descends into the
  /// other children.
  fn ascend(
    &self,
    node: GraphNodeKey,
    from: GraphNodeKey,
    up: &Carried,
    to_node: &[usize],
    radius: usize,
    found: &mut Found,
  ) -> Result<(), Report> {
    if radius > self.params.max_radius {
      return Ok(());
    }
    let others = children(self.graph, node)?
      .into_iter()
      .filter(|&(child, _)| child != from)
      .collect_vec();
    let above = self.graph.node_parent(node)?;
    let outside = above
      .map(|(_, edge)| outside_message(self.reconstruction, self.graph, edge))
      .transpose()?;
    let above_message = above
      .zip(outside.as_ref())
      .map(|((grandparent, edge), outside)| -> Result<Carried, Report> {
        Ok(Carried {
          message: propagate_raw(&self.down(self.length(edge)?), outside),
          key: Arc::clone(self.sequence(grandparent)),
          changes: self.changes(edge)?,
          no_data: self.reconstruction.edges.backward[&edge].child_no_data.clone(),
        })
      })
      .transpose()?;

    for &(child, edge) in &others {
      let siblings = others
        .iter()
        .filter(|&&(other, _)| other != child)
        .copied()
        .collect_vec();
      let carried = std::iter::once(up).chain(above_message.as_ref()).collect_vec();
      let behind = self.combine(node, &carried, &siblings, above.is_none())?;
      self.score_and_continue(node, (child, edge), &behind, to_node, radius, found)?;
    }

    let (Some((grandparent, edge)), Some(outside)) = (above, outside) else {
      return Ok(());
    };
    let below = self.combine(node, &[up], &others, false)?;
    let backward = &self.reconstruction.edges.backward[&edge];
    let changes = self.changes(edge)?;
    let length = self.length(edge)?;
    let log_lh = self.score(
      &Place {
        edge,
        radius,
        frame: node,
        outside: KeyedMessage {
          message: &outside,
          key: self.sequence(grandparent),
          changes: &changes,
          no_data: &backward.child_no_data,
        },
        below: KeyedMessage {
          message: &below,
          key: self.sequence(node),
          changes: &[],
          no_data: &[],
        },
        to_frame: to_node,
        lengths: self.midpoint(length)?,
      },
      found,
    )?;
    if log_lh < found.best - self.params.drop {
      return Ok(());
    }
    let up = Carried {
      message: propagate_raw(&self.up(length), &below),
      key: Arc::clone(self.sequence(node)),
      changes: changes.clone(),
      no_data: vec![],
    };
    let to_grandparent = merge_changes(&[to_node, &changes]);
    self.ascend(grandparent, node, &up, &to_grandparent, radius + 1, found)
  }

  /// Score the insertion into `edge` from `node` to `child`, whose parent end receives `behind` from the rest of the
  /// pruned tree, and descend into the subtree of `child`
  fn score_and_continue(
    &self,
    node: GraphNodeKey,
    (child, edge): (GraphNodeKey, GraphEdgeKey),
    behind: &SparseSeqDistribution,
    to_node: &[usize],
    radius: usize,
    found: &mut Found,
  ) -> Result<(), Report> {
    let backward = &self.reconstruction.edges.backward[&edge];
    let changes = self.changes(edge)?;
    let to_child = merge_changes(&[to_node, &changes]);
    let length = self.length(edge)?;
    let log_lh = self.score(
      &Place {
        edge,
        radius,
        frame: child,
        outside: KeyedMessage {
          message: behind,
          key: self.sequence(node),
          changes: &changes,
          no_data: &[],
        },
        below: KeyedMessage {
          message: &backward.msg_to_parent,
          key: self.sequence(child),
          changes: &[],
          no_data: &backward.child_no_data,
        },
        to_frame: &to_child,
        lengths: self.midpoint(length)?,
      },
      found,
    )?;
    if self.graph.is_leaf(child) || log_lh < found.best - self.params.drop {
      return Ok(());
    }
    let incoming = Carried {
      message: propagate_raw(&self.down(length), behind),
      key: Arc::clone(self.sequence(node)),
      changes,
      no_data: vec![],
    };
    self.descend(child, &incoming, &to_child, radius + 1, found)
  }

  /// Log-likelihood of the subtree inserted at `place`, which `found` records
  fn score(&self, place: &Place<'_>, found: &mut Found) -> Result<f64, Report> {
    let log_lh = insertion_log_lh(
      self.reconstruction,
      place.frame,
      &self.insertion(place.outside, place.below, place.to_frame),
      place.lengths,
    )?
    .value();
    let regraft = Regraft {
      edge: place.edge,
      radius: place.radius,
      lengths: place.lengths,
      log_lh,
    };
    found.push(place, regraft, || Candidate {
      regraft,
      frame: place.frame,
      outside: Carried::of(place.outside),
      below: Carried::of(place.below),
      to_frame: place.to_frame.to_vec(),
    });
    Ok(log_lh)
  }

  /// `candidate` at the lengths that maximise its likelihood
  fn optimize(&self, candidate: &Candidate) -> Result<Regraft, Report> {
    let (lengths, log_lh) = optimize_insertion(
      self.reconstruction,
      candidate.frame,
      &self.insertion(candidate.outside.keyed(), candidate.below.keyed(), &candidate.to_frame),
      candidate.regraft.lengths,
    )?;
    Ok(Regraft {
      lengths,
      log_lh: log_lh.value(),
      ..candidate.regraft
    })
  }

  fn insertion<'m>(
    &'m self,
    outside: KeyedMessage<'m>,
    below: KeyedMessage<'m>,
    to_frame: &'m [usize],
  ) -> Insertion<'m> {
    let backward = &self.reconstruction.edges.backward[&self.site.pruned];
    Insertion {
      outside,
      below,
      subtree: KeyedMessage {
        message: &backward.msg_to_parent,
        key: self.sequence(self.site.subtree_root),
        changes: to_frame,
        no_data: &backward.child_no_data,
      },
    }
  }

  /// Product at `node` of the carried messages and the messages of the subtrees of `children`
  fn combine(
    &self,
    node: GraphNodeKey,
    carried: &[&Carried],
    children: &[(GraphNodeKey, GraphEdgeKey)],
    is_root: bool,
  ) -> Result<SparseSeqDistribution, Report> {
    let backward = &self.reconstruction.edges.backward;
    let child_changes = children
      .iter()
      .map(|&(_, edge)| self.changes(edge))
      .collect::<Result<Vec<_>, Report>>()?;
    let messages = carried
      .iter()
      .map(|carried| carried.keyed())
      .chain(
        children
          .iter()
          .zip(&child_changes)
          .map(|(&(child, edge), changes)| KeyedMessage {
            message: &backward[&edge].msg_from_child,
            key: self.sequence(child),
            changes,
            no_data: &backward[&edge].child_no_data,
          }),
      )
      .collect_vec();
    let gtr = self.reconstruction.model.gtr();
    combine_keyed(
      self.sequence(node),
      &self.reconstruction.partition.obs_nodes[&node],
      &messages,
      is_root.then(|| gtr.pi()),
      &self.reconstruction.partition.alphabet,
    )
  }

  fn sequence(&self, node: GraphNodeKey) -> &'a Arc<Seq> {
    &self.reconstruction.node_states[&node].sequence
  }

  fn changes(&self, edge: GraphEdgeKey) -> Result<Vec<usize>, Report> {
    edge_key_changes(&self.reconstruction.partition, self.graph, edge)
  }

  fn length(&self, edge: GraphEdgeKey) -> Result<f64, Report> {
    edge_length(self.branch_lengths, edge)
  }

  /// Lengths of an insertion at the midpoint of an edge of `length`, with the pendant length of the pruned subtree
  fn midpoint(&self, length: f64) -> Result<AttachLengths, Report> {
    Ok(AttachLengths {
      to_parent: length / 2.0,
      to_child: length / 2.0,
      to_subtree: self.length(self.site.pruned)?,
    })
  }

  /// Propagation of a message down an edge of `length`
  fn down(&self, length: f64) -> Array2<f64> {
    propagator(self.reconstruction, length)
  }

  /// Propagation of a message up an edge of `length`
  fn up(&self, length: f64) -> Array2<f64> {
    self.down(length).t().to_owned()
  }
}

fn edge_length(branch_lengths: &EdgeMap<f64>, edge: GraphEdgeKey) -> Result<f64, Report> {
  branch_lengths
    .get(edge)
    .copied()
    .ok_or_else(|| make_internal_report!("Edge {edge} has no branch length"))
}

fn children(graph: &Graph, node: GraphNodeKey) -> Result<Vec<(GraphNodeKey, GraphEdgeKey)>, Report> {
  let node = graph
    .get_node(node)
    .ok_or_else(|| make_internal_report!("Node {node} is not in the graph"))?;
  Ok(graph.children_keys_of(node).collect())
}
