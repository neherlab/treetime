//! Scores of the places where a pruned subtree can be inserted again, walking outward from where it was pruned.
//!
//! Pruning the subtree below edge `e = (p → s)` removes `p` and joins its parent `g` and its other child `c` by one
//! edge. The walk goes two ways from that joined edge: down into the subtree of `c`, and up through `g`, from where
//! it turns down into every other subtree it passes. It carries the message of the part of the pruned tree it has
//! left behind and combines it at each node with the stored messages of the subtrees it does not enter, so that
//! every message it uses describes the pruned tree, never the subtree `e`. At each edge, the insertion of the subtree
//! at the midpoint is scored by `fn insertion_log_lh()`; the subtree keeps its pendant length. The best places, and
//! the place the subtree was pruned from, are then scored again at the lengths that maximise their likelihood.
//! Every score is the sum over the partitions, which share the tree and its branch lengths and each have their own
//! messages, keys and substitution model; the walk visits the same places in all of them.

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
use itertools::{Itertools, izip};
use ndarray::Array2;
use std::sync::Arc;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::{EdgeMap, NodeMap};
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

/// One list of positions per partition: where the keys of two nodes can differ in each partition
type Changes = Vec<Vec<usize>>;

/// The lists of `lists` merged partition by partition
fn merge_each(lists: &[&Changes]) -> Changes {
  let n_parts = lists.first().map_or(0, |list| list.len());
  (0..n_parts)
    .map(|part| merge_changes(&lists.iter().map(|list| list[part].as_slice()).collect_vec()))
    .collect()
}

/// An owned `KeyedMessage`: the message of one partition that the walk carries to the node it reaches, or keeps for
/// a candidate place
struct CarriedPart {
  message: SparseSeqDistribution,
  key: Arc<Seq>,
  changes: Vec<usize>,
  no_data: Vec<(usize, usize)>,
}

impl CarriedPart {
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

/// The carried messages of all partitions, in the order of the partitions
struct Carried(Vec<CarriedPart>);

impl Carried {
  fn of(keyed: &[KeyedMessage<'_>]) -> Self {
    Self(keyed.iter().map(|&keyed| CarriedPart::of(keyed)).collect())
  }

  fn keyed(&self) -> Vec<KeyedMessage<'_>> {
    self.0.iter().map(CarriedPart::keyed).collect()
  }
}

/// A place to optimise: the edge's child end `frame`, the messages from both ends, and the positions where the keys
/// of the subtree root and of `frame` can differ
struct Candidate {
  regraft: Regraft,
  frame: GraphNodeKey,
  outside: Carried,
  below: Carried,
  to_frame: Changes,
}

/// An insertion as the walk scores it, with the messages of every partition
struct Place<'m> {
  edge: GraphEdgeKey,
  radius: usize,
  frame: GraphNodeKey,
  outside: Vec<KeyedMessage<'m>>,
  below: Vec<KeyedMessage<'m>>,
  to_frame: &'m Changes,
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

/// Scores of the insertions of the subtree below `pruned` into the edges of the tree without it, within `params`,
/// summed over the partitions `parts`, which share the tree and its branch lengths. The pruned subtree's parent must
/// have one other child and must not be the root.
pub(crate) fn regraft_scores(
  parts: &[SparseReconstruction],
  graph: &Graph,
  branch_lengths: &EdgeMap<f64>,
  pruned: GraphEdgeKey,
  params: WalkParams,
) -> Result<WalkScores, Report> {
  if parts.is_empty() {
    return Err(make_internal_report!("The regraft walk needs at least one partition"));
  }
  let sequences = parts
    .iter()
    .map(|part| part.fitch_sequences(graph))
    .collect::<Result<Vec<_>, Report>>()?;
  let walk = Walk::new(parts, &sequences, graph, branch_lengths, pruned, params)?;
  let site = walk.site;
  let mut found = Found {
    regrafts: vec![],
    best: f64::NEG_INFINITY,
    candidates: vec![],
    keep: params.optimize,
  };
  let joined_changes = merge_each(&[&walk.changes(site.above_edge)?, &walk.changes(site.sibling_edge)?]);
  let to_sibling = merge_each(&[&walk.changes(pruned)?, &walk.changes(site.sibling_edge)?]);
  let outside_messages = walk.outside(site.above_edge)?;
  let outside = izip!(0.., parts, &outside_messages, &joined_changes)
    .map(|(index, part, message, changes)| KeyedMessage {
      message,
      key: walk.sequence(index, site.grandparent),
      changes,
      no_data: &part.edges.backward[&site.above_edge].child_no_data,
    })
    .collect_vec();
  let below = izip!(0.., parts)
    .map(|(index, part)| {
      let sibling = &part.edges.backward[&site.sibling_edge];
      KeyedMessage {
        message: &sibling.msg_to_parent,
        key: walk.sequence(index, site.sibling),
        changes: &[],
        no_data: &sibling.child_no_data,
      }
    })
    .collect_vec();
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
  let joined = to_parent + to_child;
  let down = Carried(
    izip!(0.., &home.outside)
      .map(|(index, &keyed)| CarriedPart {
        message: propagate_raw(&walk.down(index, joined), keyed.message),
        ..CarriedPart::of(keyed)
      })
      .collect(),
  );
  let up = Carried(
    izip!(0.., &home.below, &joined_changes)
      .map(|(index, &keyed, changes)| CarriedPart {
        message: propagate_raw(&walk.up(index, joined), keyed.message),
        changes: changes.clone(),
        ..CarriedPart::of(keyed)
      })
      .collect(),
  );
  let home = Candidate {
    regraft: found.regrafts[0],
    frame: home.frame,
    outside: Carried::of(&home.outside),
    below: Carried::of(&home.below),
    to_frame: to_sibling.clone(),
  };

  walk.descend(site.sibling, &down, &to_sibling, 1, &mut found)?;
  let to_grandparent = merge_each(&[&walk.changes(pruned)?, &walk.changes(site.above_edge)?]);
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
  parts: &'a [SparseReconstruction],
  /// The Fitch sequences of the nodes of each partition
  sequences: &'a [NodeMap<Arc<Seq>>],
  graph: &'a Graph,
  branch_lengths: &'a EdgeMap<f64>,
  params: WalkParams,
  site: PrunedSite,
}

impl<'a> Walk<'a> {
  fn new(
    parts: &'a [SparseReconstruction],
    sequences: &'a [NodeMap<Arc<Seq>>],
    graph: &'a Graph,
    branch_lengths: &'a EdgeMap<f64>,
    pruned: GraphEdgeKey,
    params: WalkParams,
  ) -> Result<Self, Report> {
    Ok(Self {
      parts,
      sequences,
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
    to_node: &Changes,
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
    to_node: &Changes,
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
    let outside = above.map(|(_, edge)| self.outside(edge)).transpose()?;
    let above_message = above
      .zip(outside.as_ref())
      .map(|((grandparent, edge), outside)| -> Result<Carried, Report> {
        let length = self.length(edge)?;
        let changes = self.changes(edge)?;
        Ok(Carried(
          izip!(0.., self.parts, outside, changes)
            .map(|(index, part, outside, changes)| CarriedPart {
              message: propagate_raw(&self.down(index, length), outside),
              key: Arc::clone(self.sequence(index, grandparent)),
              changes,
              no_data: part.edges.backward[&edge].child_no_data.clone(),
            })
            .collect(),
        ))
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
    let changes = self.changes(edge)?;
    let length = self.length(edge)?;
    let log_lh = self.score(
      &Place {
        edge,
        radius,
        frame: node,
        outside: izip!(0.., self.parts, &outside, &changes)
          .map(|(index, part, message, changes)| KeyedMessage {
            message,
            key: self.sequence(index, grandparent),
            changes,
            no_data: &part.edges.backward[&edge].child_no_data,
          })
          .collect(),
        below: izip!(0.., &below)
          .map(|(index, message)| KeyedMessage {
            message,
            key: self.sequence(index, node),
            changes: &[],
            no_data: &[],
          })
          .collect(),
        to_frame: to_node,
        lengths: self.midpoint(length)?,
      },
      found,
    )?;
    if log_lh < found.best - self.params.drop {
      return Ok(());
    }
    let up = Carried(
      izip!(0.., &below, &changes)
        .map(|(index, below, changes)| CarriedPart {
          message: propagate_raw(&self.up(index, length), below),
          key: Arc::clone(self.sequence(index, node)),
          changes: changes.clone(),
          no_data: vec![],
        })
        .collect(),
    );
    let to_grandparent = merge_each(&[to_node, &changes]);
    self.ascend(grandparent, node, &up, &to_grandparent, radius + 1, found)
  }

  /// Score the insertion into `edge` from `node` to `child`, whose parent end receives `behind` from the rest of the
  /// pruned tree in each partition, and descend into the subtree of `child`
  fn score_and_continue(
    &self,
    node: GraphNodeKey,
    (child, edge): (GraphNodeKey, GraphEdgeKey),
    behind: &[SparseSeqDistribution],
    to_node: &Changes,
    radius: usize,
    found: &mut Found,
  ) -> Result<(), Report> {
    let changes = self.changes(edge)?;
    let to_child = merge_each(&[to_node, &changes]);
    let length = self.length(edge)?;
    let log_lh = self.score(
      &Place {
        edge,
        radius,
        frame: child,
        outside: izip!(0.., behind, &changes)
          .map(|(index, message, changes)| KeyedMessage {
            message,
            key: self.sequence(index, node),
            changes,
            no_data: &[],
          })
          .collect(),
        below: izip!(0.., self.parts)
          .map(|(index, part)| {
            let backward = &part.edges.backward[&edge];
            KeyedMessage {
              message: &backward.msg_to_parent,
              key: self.sequence(index, child),
              changes: &[],
              no_data: &backward.child_no_data,
            }
          })
          .collect(),
        to_frame: &to_child,
        lengths: self.midpoint(length)?,
      },
      found,
    )?;
    if self.graph.is_leaf(child) || log_lh < found.best - self.params.drop {
      return Ok(());
    }
    let incoming = Carried(
      izip!(0.., behind, changes)
        .map(|(index, behind, changes)| CarriedPart {
          message: propagate_raw(&self.down(index, length), behind),
          key: Arc::clone(self.sequence(index, node)),
          changes,
          no_data: vec![],
        })
        .collect(),
    );
    self.descend(child, &incoming, &to_child, radius + 1, found)
  }

  /// Log-likelihood of the subtree inserted at `place`, summed over the partitions, which `found` records
  fn score(&self, place: &Place<'_>, found: &mut Found) -> Result<f64, Report> {
    let log_lh = insertion_log_lh(
      self.parts,
      place.frame,
      &self.insertions(place.frame, &place.outside, &place.below, place.to_frame),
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
      outside: Carried::of(&place.outside),
      below: Carried::of(&place.below),
      to_frame: place.to_frame.clone(),
    });
    Ok(log_lh)
  }

  /// `candidate` at the lengths that maximise its likelihood
  fn optimize(&self, candidate: &Candidate) -> Result<Regraft, Report> {
    let (lengths, log_lh) = optimize_insertion(
      self.parts,
      candidate.frame,
      &self.insertions(
        candidate.frame,
        &candidate.outside.keyed(),
        &candidate.below.keyed(),
        &candidate.to_frame,
      ),
      candidate.regraft.lengths,
    )?;
    Ok(Regraft {
      lengths,
      log_lh: log_lh.value(),
      ..candidate.regraft
    })
  }

  /// The insertion of the pruned subtree between `outside` and `below`, in each partition
  fn insertions<'m>(
    &'m self,
    frame: GraphNodeKey,
    outside: &[KeyedMessage<'m>],
    below: &[KeyedMessage<'m>],
    to_frame: &'m Changes,
  ) -> Vec<Insertion<'m>> {
    izip!(0.., self.parts, outside, below, to_frame)
      .map(|(index, part, &outside, &below, to_frame)| {
        let backward = &part.edges.backward[&self.site.pruned];
        Insertion {
          frame: self.sequence(index, frame),
          outside,
          below,
          subtree: KeyedMessage {
            message: &backward.msg_to_parent,
            key: self.sequence(index, self.site.subtree_root),
            changes: to_frame,
            no_data: &backward.child_no_data,
          },
        }
      })
      .collect()
  }

  /// Product at `node`, in each partition, of the carried messages and the messages of the subtrees of `children`
  fn combine(
    &self,
    node: GraphNodeKey,
    carried: &[&Carried],
    children: &[(GraphNodeKey, GraphEdgeKey)],
    is_root: bool,
  ) -> Result<Vec<SparseSeqDistribution>, Report> {
    let child_changes = children
      .iter()
      .map(|&(_, edge)| self.changes(edge))
      .collect::<Result<Vec<_>, Report>>()?;
    izip!(0.., self.parts)
      .map(|(index, part)| {
        let backward = &part.edges.backward;
        let messages = carried
          .iter()
          .map(|carried| carried.0[index].keyed())
          .chain(
            children
              .iter()
              .zip(&child_changes)
              .map(|(&(child, edge), changes)| KeyedMessage {
                message: &backward[&edge].msg_from_child,
                key: self.sequence(index, child),
                changes: &changes[index],
                no_data: &backward[&edge].child_no_data,
              }),
          )
          .collect_vec();
        combine_keyed(
          self.sequence(index, node),
          &part.partition.obs_nodes[&node],
          &messages,
          is_root.then(|| part.gtr.pi()),
          &part.partition.alphabet,
        )
      })
      .collect()
  }

  /// The message from the rest of the tree at the child end of `edge`, in each partition
  fn outside(&self, edge: GraphEdgeKey) -> Result<Vec<SparseSeqDistribution>, Report> {
    let (parent, _) = self.graph.edge_endpoints(edge)?;
    izip!(0.., self.parts)
      .map(|(index, part)| outside_message(part, self.graph, edge, self.sequence(index, parent)))
      .collect()
  }

  fn sequence(&self, part: usize, node: GraphNodeKey) -> &'a Arc<Seq> {
    &self.sequences[part][&node]
  }

  fn changes(&self, edge: GraphEdgeKey) -> Result<Changes, Report> {
    self
      .parts
      .iter()
      .map(|part| edge_key_changes(&part.partition, self.graph, edge))
      .collect()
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

  /// Propagation of a message of partition `part` down an edge of `length`
  fn down(&self, part: usize, length: f64) -> Array2<f64> {
    propagator(&self.parts[part], length)
  }

  /// Propagation of a message of partition `part` up an edge of `length`
  fn up(&self, part: usize, length: f64) -> Array2<f64> {
    self.down(part, length).t().to_owned()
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
