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
  AttachLengths, Insertion, KeyedMessage, combine_keyed, edge_event_ranges, extend_key, insertion_log_lh,
  optimize_insertion, outside_message, propagator, states_at,
};
use crate::partition::marginal::sparse::message::propagate_raw;
use crate::partition::marginal::sparse::path_states::{PathSeq, PathStates};
use crate::partition::storage::sparse::SparseSeqDistribution;
use eyre::Report;
use itertools::{Itertools, izip};
use ndarray::Array2;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_primitives::AsciiChar;

#[derive(Clone, Copy, Debug)]
pub(crate) struct WalkParams {
  pub(crate) max_radius: usize,
  pub(crate) drop: f64,
  pub(crate) optimize: usize,
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct Regraft {
  pub(crate) edge: GraphEdgeKey,
  pub(crate) radius: usize,
  pub(crate) lengths: AttachLengths,
  pub(crate) log_lh: f64,
}

pub(crate) struct WalkScores {
  pub(crate) regrafts: Vec<Regraft>,
  pub(crate) optimized: Vec<Regraft>,
}

type Key = Vec<(usize, AsciiChar)>;

type Keys = Vec<Key>;

fn extend_each(keys: &Keys, crossed: &Keys) -> Keys {
  izip!(keys, crossed)
    .map(|(key, crossed)| extend_key(key, crossed))
    .collect()
}

struct CarriedPart {
  message: SparseSeqDistribution,
  key: Key,
  no_data: Vec<(usize, usize)>,
}

impl CarriedPart {
  fn of(keyed: KeyedMessage<'_>) -> Self {
    Self {
      message: keyed.message.clone(),
      key: keyed.key.to_vec(),
      no_data: keyed.no_data.to_vec(),
    }
  }

  fn keyed(&self) -> KeyedMessage<'_> {
    KeyedMessage {
      message: &self.message,
      key: &self.key,
      no_data: &self.no_data,
    }
  }
}

struct Carried(Vec<CarriedPart>);

impl Carried {
  fn of(keyed: &[KeyedMessage<'_>]) -> Self {
    Self(keyed.iter().map(|&keyed| CarriedPart::of(keyed)).collect())
  }

  fn keyed(&self) -> Vec<KeyedMessage<'_>> {
    self.0.iter().map(CarriedPart::keyed).collect()
  }
}

struct Candidate {
  regraft: Regraft,
  frame: GraphNodeKey,
  outside: Carried,
  below: Carried,
  to_frame: Keys,
}

struct Place<'m> {
  edge: GraphEdgeKey,
  radius: usize,
  frame: GraphNodeKey,
  outside: Vec<KeyedMessage<'m>>,
  below: Vec<KeyedMessage<'m>>,
  to_frame: &'m Keys,
  lengths: AttachLengths,
}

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
  let schedule = GraphSchedule::new(graph)?;
  let states = parts
    .iter()
    .map(|part| PathStates::new(&part.partition, &schedule, &part.node_states))
    .collect::<Result<Vec<_>, Report>>()?;
  let walk = Walk::new(parts, &states, graph, branch_lengths, pruned, params)?;
  let site = walk.site;
  let mut found = Found {
    regrafts: vec![],
    best: f64::NEG_INFINITY,
    candidates: vec![],
    keep: params.optimize,
  };
  let none = walk.empty();
  let joined = extend_each(
    &walk.crossed(site.above_edge, site.grandparent)?,
    &walk.crossed(site.sibling_edge, site.parent)?,
  );
  let to_sibling = extend_each(
    &walk.crossed(pruned, site.subtree_root)?,
    &walk.crossed(site.sibling_edge, site.parent)?,
  );
  let outside_messages = walk.outside(site.above_edge)?;
  let outside = izip!(parts, &outside_messages, &joined)
    .map(|(part, message, key)| KeyedMessage {
      message,
      key,
      no_data: &part.edges.backward[&site.above_edge].child_no_data,
    })
    .collect_vec();
  let below = izip!(parts, &none)
    .map(|(part, key)| {
      let sibling = &part.edges.backward[&site.sibling_edge];
      KeyedMessage {
        message: &sibling.msg_to_parent,
        key,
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
  let length = to_parent + to_child;
  let down = Carried(
    izip!(0.., &home.outside)
      .map(|(index, &keyed)| CarriedPart {
        message: propagate_raw(&walk.down(index, length), keyed.message),
        ..CarriedPart::of(keyed)
      })
      .collect(),
  );
  let up_key = extend_each(
    &walk.crossed(site.sibling_edge, site.sibling)?,
    &walk.crossed(site.above_edge, site.parent)?,
  );
  let up = Carried(
    izip!(0.., &home.below, up_key)
      .map(|(index, &keyed, key)| CarriedPart {
        message: propagate_raw(&walk.up(index, length), keyed.message),
        key,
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
  let to_grandparent = extend_each(
    &walk.crossed(pruned, site.subtree_root)?,
    &walk.crossed(site.above_edge, site.parent)?,
  );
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

pub(crate) fn prunable(graph: &Graph, pruned: GraphEdgeKey) -> Result<bool, Report> {
  let (parent, _) = graph.edge_endpoints(pruned)?;
  Ok(graph.node_parent(parent)?.is_some() && children(graph, parent)?.len() == 2)
}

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
  states: &'a [PathStates<'a>],
  graph: &'a Graph,
  branch_lengths: &'a EdgeMap<f64>,
  params: WalkParams,
  site: PrunedSite,
}

impl<'a> Walk<'a> {
  fn new(
    parts: &'a [SparseReconstruction],
    states: &'a [PathStates<'a>],
    graph: &'a Graph,
    branch_lengths: &'a EdgeMap<f64>,
    pruned: GraphEdgeKey,
    params: WalkParams,
  ) -> Result<Self, Report> {
    Ok(Self {
      parts,
      states,
      graph,
      branch_lengths,
      params,
      site: PrunedSite::new(graph, pruned)?,
    })
  }

  fn descend(
    &self,
    node: GraphNodeKey,
    incoming: &Carried,
    to_node: &Keys,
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

  fn ascend(
    &self,
    node: GraphNodeKey,
    from: GraphNodeKey,
    up: &Carried,
    to_node: &Keys,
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
    let above_keys = above
      .map(|(grandparent, edge)| self.crossed(edge, grandparent))
      .transpose()?;
    let above_message = above
      .zip(outside.as_ref())
      .zip(above_keys.as_ref())
      .map(|(((_, edge), outside), keys)| -> Result<Carried, Report> {
        let length = self.length(edge)?;
        Ok(Carried(
          izip!(0.., self.parts, outside, keys)
            .map(|(index, part, outside, key)| CarriedPart {
              message: propagate_raw(&self.down(index, length), outside),
              key: key.clone(),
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

    let (Some((grandparent, edge)), Some(outside), Some(above_keys)) = (above, outside, above_keys) else {
      return Ok(());
    };
    let below = self.combine(node, &[up], &others, false)?;
    let none = self.empty();
    let length = self.length(edge)?;
    let log_lh = self.score(
      &Place {
        edge,
        radius,
        frame: node,
        outside: izip!(self.parts, &outside, &above_keys)
          .map(|(part, message, key)| KeyedMessage {
            message,
            key,
            no_data: &part.edges.backward[&edge].child_no_data,
          })
          .collect(),
        below: izip!(&below, &none)
          .map(|(message, key)| KeyedMessage {
            message,
            key,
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
    let crossed = self.crossed(edge, node)?;
    let up = Carried(
      izip!(0.., &below, &crossed)
        .map(|(index, below, key)| CarriedPart {
          message: propagate_raw(&self.up(index, length), below),
          key: key.clone(),
          no_data: vec![],
        })
        .collect(),
    );
    let to_grandparent = extend_each(to_node, &crossed);
    self.ascend(grandparent, node, &up, &to_grandparent, radius + 1, found)
  }

  fn score_and_continue(
    &self,
    node: GraphNodeKey,
    (child, edge): (GraphNodeKey, GraphEdgeKey),
    behind: &[SparseSeqDistribution],
    to_node: &Keys,
    radius: usize,
    found: &mut Found,
  ) -> Result<(), Report> {
    let crossed = self.crossed(edge, node)?;
    let to_child = extend_each(to_node, &crossed);
    let none = self.empty();
    let length = self.length(edge)?;
    let log_lh = self.score(
      &Place {
        edge,
        radius,
        frame: child,
        outside: izip!(behind, &crossed)
          .map(|(message, key)| KeyedMessage {
            message,
            key,
            no_data: &[],
          })
          .collect(),
        below: izip!(self.parts, &none)
          .map(|(part, key)| {
            let backward = &part.edges.backward[&edge];
            KeyedMessage {
              message: &backward.msg_to_parent,
              key,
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
      izip!(0.., behind, crossed)
        .map(|(index, behind, key)| CarriedPart {
          message: propagate_raw(&self.down(index, length), behind),
          key,
          no_data: vec![],
        })
        .collect(),
    );
    self.descend(child, &incoming, &to_child, radius + 1, found)
  }

  fn score(&self, place: &Place<'_>, found: &mut Found) -> Result<f64, Report> {
    let frames = self.frames(place.frame);
    let log_lh = insertion_log_lh(
      self.parts,
      place.frame,
      &self.insertions(&frames, &place.outside, &place.below, place.to_frame),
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

  fn optimize(&self, candidate: &Candidate) -> Result<Regraft, Report> {
    let frames = self.frames(candidate.frame);
    let (lengths, log_lh) = optimize_insertion(
      self.parts,
      candidate.frame,
      &self.insertions(
        &frames,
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

  fn insertions<'m>(
    &'m self,
    frames: &'m [PathSeq<'m, 'a>],
    outside: &[KeyedMessage<'m>],
    below: &[KeyedMessage<'m>],
    to_frame: &'m Keys,
  ) -> Vec<Insertion<'m>> {
    izip!(self.parts, frames, outside, below, to_frame)
      .map(|(part, frame, &outside, &below, key)| {
        let backward = &part.edges.backward[&self.site.pruned];
        Insertion {
          frame,
          outside,
          below,
          subtree: KeyedMessage {
            message: &backward.msg_to_parent,
            key,
            no_data: &backward.child_no_data,
          },
        }
      })
      .collect()
  }

  fn combine(
    &self,
    node: GraphNodeKey,
    carried: &[&Carried],
    children: &[(GraphNodeKey, GraphEdgeKey)],
    is_root: bool,
  ) -> Result<Vec<SparseSeqDistribution>, Report> {
    let child_keys = children
      .iter()
      .map(|&(child, edge)| self.crossed(edge, child))
      .collect::<Result<Vec<_>, Report>>()?;
    izip!(0.., self.parts)
      .map(|(index, part)| {
        let backward = &part.edges.backward;
        let messages = carried
          .iter()
          .map(|carried| carried.0[index].keyed())
          .chain(children.iter().zip(&child_keys).map(|(&(_, edge), keys)| KeyedMessage {
            message: &backward[&edge].msg_from_child,
            key: &keys[index],
            no_data: &backward[&edge].child_no_data,
          }))
          .collect_vec();
        combine_keyed(
          &self.states[index].node(node),
          &part.partition.obs_nodes[&node],
          &messages,
          is_root.then(|| part.gtr.pi()),
          &part.partition.alphabet,
        )
      })
      .collect()
  }

  fn outside(&self, edge: GraphEdgeKey) -> Result<Vec<SparseSeqDistribution>, Report> {
    let (parent, _) = self.graph.edge_endpoints(edge)?;
    izip!(self.parts, self.states)
      .map(|(part, states)| outside_message(part, self.graph, edge, &states.node(parent)))
      .collect()
  }

  fn frames(&self, node: GraphNodeKey) -> Vec<PathSeq<'_, 'a>> {
    self.states.iter().map(|states| states.node(node)).collect()
  }

  fn crossed(&self, edge: GraphEdgeKey, from: GraphNodeKey) -> Result<Keys, Report> {
    izip!(self.parts, self.states)
      .map(|(part, states)| {
        let ranges = edge_event_ranges(&part.partition, self.graph, edge)?;
        Ok(states_at(&states.node(from), &ranges))
      })
      .collect()
  }

  fn empty(&self) -> Keys {
    vec![vec![]; self.parts.len()]
  }

  fn length(&self, edge: GraphEdgeKey) -> Result<f64, Report> {
    edge_length(self.branch_lengths, edge)
  }

  fn midpoint(&self, length: f64) -> Result<AttachLengths, Report> {
    Ok(AttachLengths {
      to_parent: length / 2.0,
      to_child: length / 2.0,
      to_subtree: self.length(self.site.pruned)?,
    })
  }

  fn down(&self, part: usize, length: f64) -> Array2<f64> {
    propagator(&self.parts[part], length)
  }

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
