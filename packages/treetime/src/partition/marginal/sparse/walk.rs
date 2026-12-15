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
use std::ops::Range;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_primitives::AsciiChar;

#[cfg(test)]
pub(crate) fn regraft_scores(
  parts: &[SparseReconstruction],
  graph: &Graph,
  branch_lengths: &EdgeMap<f64>,
  pruned: GraphEdgeKey,
  params: WalkParams,
) -> Result<WalkScores, Report> {
  RegraftWalker::new(parts, graph, branch_lengths)?.scores(pruned, params)
}

pub(crate) struct RegraftWalker<'a> {
  parts: &'a [SparseReconstruction],
  states: Vec<PathStates<'a>>,
  graph: &'a Graph,
  branch_lengths: &'a EdgeMap<f64>,
}

impl<'a> RegraftWalker<'a> {
  pub(crate) fn new(
    parts: &'a [SparseReconstruction],
    graph: &'a Graph,
    branch_lengths: &'a EdgeMap<f64>,
  ) -> Result<Self, Report> {
    if parts.is_empty() {
      return Err(make_internal_report!("The regraft walk needs at least one partition"));
    }
    let schedule = GraphSchedule::new(graph)?;
    let states = parts
      .iter()
      .map(|part| PathStates::new(&part.partition, &schedule, &part.node_states))
      .collect::<Result<Vec<_>, Report>>()?;
    Ok(Self {
      parts,
      states,
      graph,
      branch_lengths,
    })
  }

  pub(crate) fn scores(&self, pruned: GraphEdgeKey, params: WalkParams) -> Result<WalkScores, Report> {
    walk_scores(
      &Walk::new(
        self.parts,
        &self.states,
        self.graph,
        self.branch_lengths,
        pruned,
        params,
      )?,
      params,
    )
  }
}

fn walk_scores(walk: &Walk<'_>, params: WalkParams) -> Result<WalkScores, Report> {
  let mut found = Found {
    regrafts: vec![],
    best: f64::NEG_INFINITY,
    candidates: vec![],
    keep: params.optimize,
  };
  let home = match walk.site.above {
    Some(above) if walk.site.binary => walk.walk_joined_edge(above, &mut found)?,
    _ => walk.walk_polytomy(&mut found)?,
  };

  let optimized = std::iter::once(&home)
    .chain(found.candidates.iter().filter(|candidate| candidate.regraft.radius > 0))
    .map(|candidate| walk.optimize(candidate))
    .collect::<Result<Vec<_>, Report>>()?;
  Ok(WalkScores {
    regrafts: found.regrafts,
    optimized,
  })
}

pub(crate) struct WalkScores {
  pub(crate) regrafts: Vec<Regraft>,
  pub(crate) optimized: Vec<Regraft>,
}

pub(crate) fn prunable(graph: &Graph, pruned: GraphEdgeKey) -> Result<bool, Report> {
  let (parent, _) = graph.edge_endpoints(pruned)?;
  Ok(graph.node_parent(parent)?.is_some() || children(graph, parent)?.len() > 2)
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
  let (target_parent, _) = graph.edge_endpoints(regraft.edge)?;
  match site.above {
    _ if regraft.radius == 0 => {
      if let Some((_, above_edge)) = site.above.filter(|_| site.binary) {
        branch_lengths.insert(above_edge, to_parent);
      }
      branch_lengths.insert(site.sibling_edge, to_child);
    },
    Some((grandparent, above_edge)) if site.binary => {
      let joined = edge_length(branch_lengths, above_edge)? + edge_length(branch_lengths, site.sibling_edge)?;
      graph.reparent_edge(site.sibling_edge, grandparent)?;
      graph.reparent_edge(above_edge, target_parent)?;
      graph.reparent_edge(regraft.edge, site.parent)?;
      graph.build()?;
      branch_lengths.insert(site.sibling_edge, joined);
      branch_lengths.insert(above_edge, to_parent);
      branch_lengths.insert(regraft.edge, to_child);
    },
    _ => {
      let node = graph.add_node();
      let above_node = graph.add_edge(target_parent, node)?;
      graph.reparent_edge(regraft.edge, node)?;
      graph.reparent_edge(pruned, node)?;
      graph.build()?;
      branch_lengths.insert(above_node, to_parent);
      branch_lengths.insert(regraft.edge, to_child);
    },
  }
  branch_lengths.insert(pruned, to_subtree);
  Ok(())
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

  fn walk_joined_edge(
    &self,
    (grandparent, above_edge): (GraphNodeKey, GraphEdgeKey),
    found: &mut Found,
  ) -> Result<Candidate, Report> {
    let site = self.site;
    let none = self.empty();
    let joined = extend_each(
      &self.crossed(above_edge, grandparent)?,
      &self.crossed(site.sibling_edge, site.parent)?,
    );
    let to_sibling = extend_each(
      &self.crossed(site.pruned, site.subtree_root)?,
      &self.crossed(site.sibling_edge, site.parent)?,
    );
    let outside_messages = self.outside(above_edge)?;
    let outside = izip!(self.parts, &outside_messages, &joined)
      .map(|(part, message, key)| KeyedMessage {
        message,
        key,
        no_data: &part.edges.backward[&above_edge].child_no_data,
      })
      .collect_vec();
    let (to_parent, to_child) = (self.length(above_edge)?, self.length(site.sibling_edge)?);
    let home = Place {
      edge: site.sibling_edge,
      radius: 0,
      frame: site.sibling,
      outside,
      below: self.sibling_below(&none),
      to_frame: &to_sibling,
      lengths: AttachLengths {
        to_parent,
        to_child,
        to_subtree: self.length(site.pruned)?,
      },
    };
    let regraft = self.score(&home, found)?;
    let length = to_parent + to_child;
    let down = Carried(
      izip!(0.., &home.outside)
        .map(|(index, &keyed)| CarriedPart {
          message: propagate_raw(&self.down(index, length), keyed.message),
          ..CarriedPart::of(keyed)
        })
        .collect(),
    );
    let up_key = extend_each(
      &self.crossed(site.sibling_edge, site.sibling)?,
      &self.crossed(above_edge, site.parent)?,
    );
    let up = Carried(
      izip!(0.., &home.below, up_key)
        .map(|(index, &keyed, key)| CarriedPart {
          message: propagate_raw(&self.up(index, length), keyed.message),
          key,
          ..CarriedPart::of(keyed)
        })
        .collect(),
    );
    let candidate = Candidate::of(&home, regraft, 0..3);

    self.descend(site.sibling, &down, &to_sibling, 1, found)?;
    let to_grandparent = extend_each(
      &self.crossed(site.pruned, site.subtree_root)?,
      &self.crossed(above_edge, site.parent)?,
    );
    self.ascend(grandparent, above_edge, Some(&up), &to_grandparent, 1, found)?;
    Ok(candidate)
  }

  fn walk_polytomy(&self, found: &mut Found) -> Result<Candidate, Report> {
    let site = self.site;
    let none = self.empty();
    let to_parent = self.crossed(site.pruned, site.subtree_root)?;
    let crossed = self.crossed(site.sibling_edge, site.parent)?;
    let to_sibling = extend_each(&to_parent, &crossed);
    let others = children(self.graph, site.parent)?
      .into_iter()
      .filter(|&(child, _)| child != site.subtree_root && child != site.sibling)
      .collect_vec();
    let above = self.above(site.parent)?;
    let carried = above.iter().map(|above| &above.carried).collect_vec();
    let behind = self.combine(site.parent, &carried, &[], &others, above.is_none())?;
    let home = Place {
      edge: site.sibling_edge,
      radius: 0,
      frame: site.sibling,
      outside: izip!(&behind, &crossed)
        .map(|(message, key)| KeyedMessage {
          message,
          key,
          no_data: &[],
        })
        .collect(),
      below: self.sibling_below(&none),
      to_frame: &to_sibling,
      lengths: AttachLengths {
        to_parent: 0.0,
        to_child: self.length(site.sibling_edge)?,
        to_subtree: self.length(site.pruned)?,
      },
    };
    let regraft = self.score(&home, found)?;
    let candidate = Candidate::of(&home, regraft, 1..3);
    self.ascend(site.parent, site.pruned, None, &to_parent, 1, found)?;
    Ok(candidate)
  }

  fn sibling_below<'m>(&'m self, none: &'m Keys) -> Vec<KeyedMessage<'m>> {
    izip!(self.parts, none)
      .map(|(part, key)| {
        let sibling = &part.edges.backward[&self.site.sibling_edge];
        KeyedMessage {
          message: &sibling.msg_to_parent,
          key,
          no_data: &sibling.child_no_data,
        }
      })
      .collect()
  }

  fn above(&self, node: GraphNodeKey) -> Result<Option<Above>, Report> {
    let Some((grandparent, edge)) = self.graph.node_parent(node)? else {
      return Ok(None);
    };
    let outside = self.outside(edge)?;
    let keys = self.crossed(edge, grandparent)?;
    let length = self.length(edge)?;
    let carried = Carried(
      izip!(0.., self.parts, &outside, &keys)
        .map(|(index, part, outside, key)| CarriedPart {
          message: propagate_raw(&self.down(index, length), outside),
          key: key.clone(),
          no_data: part.edges.backward[&edge].child_no_data.clone(),
        })
        .collect(),
    );
    Ok(Some(Above {
      grandparent,
      edge,
      outside,
      keys,
      carried,
    }))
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
    let behinds = self.behind_each(node, &[incoming], &children, false)?;
    for (&(child, edge), behind) in izip!(&children, &behinds) {
      self.score_and_continue(node, (child, edge), behind, to_node, radius, found)?;
    }
    Ok(())
  }

  fn ascend(
    &self,
    node: GraphNodeKey,
    from: GraphEdgeKey,
    up: Option<&Carried>,
    to_node: &Keys,
    radius: usize,
    found: &mut Found,
  ) -> Result<(), Report> {
    if radius > self.params.max_radius {
      return Ok(());
    }
    let others = children(self.graph, node)?
      .into_iter()
      .filter(|&(_, edge)| edge != from)
      .collect_vec();
    let above = self.above(node)?;
    let carried = up
      .into_iter()
      .chain(above.as_ref().map(|above| &above.carried))
      .collect_vec();
    let behinds = self.behind_each(node, &carried, &others, above.is_none())?;
    for (&(child, edge), behind) in izip!(&others, &behinds) {
      self.score_and_continue(node, (child, edge), behind, to_node, radius, found)?;
    }

    let Some(Above {
      grandparent,
      edge,
      outside,
      keys,
      ..
    }) = above
    else {
      return Ok(());
    };
    let below = self.combine(node, &up.into_iter().collect_vec(), &[], &others, false)?;
    let none = self.empty();
    let length = self.length(edge)?;
    let log_lh = self
      .score(
        &Place {
          edge,
          radius,
          frame: node,
          outside: izip!(self.parts, &outside, &keys)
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
      )?
      .log_lh;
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
    self.ascend(grandparent, edge, Some(&up), &to_grandparent, radius + 1, found)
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
    let log_lh = self
      .score(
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
      )?
      .log_lh;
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

  fn score(&self, place: &Place<'_>, found: &mut Found) -> Result<Regraft, Report> {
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
    found.push(place, regraft, || Candidate::of(place, regraft, 0..3));
    Ok(regraft)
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
      candidate.arms.clone(),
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

  fn behind_each(
    &self,
    node: GraphNodeKey,
    carried: &[&Carried],
    children: &[(GraphNodeKey, GraphEdgeKey)],
    is_root: bool,
  ) -> Result<Vec<Vec<SparseSeqDistribution>>, Report> {
    if children.len() <= 3 {
      return children
        .iter()
        .map(|&(child, _)| {
          let others = children
            .iter()
            .filter(|&&(other, _)| other != child)
            .copied()
            .collect_vec();
          self.combine(node, carried, &[], &others, is_root)
        })
        .collect();
    }
    let products = |order: &mut dyn Iterator<Item = &(GraphNodeKey, GraphEdgeKey)>| {
      let mut products: Vec<Vec<SparseSeqDistribution>> = Vec::with_capacity(children.len());
      for &child in order {
        let next = self.combine(node, &[], &products.last().into_iter().collect_vec(), &[child], false)?;
        products.push(next);
      }
      Ok::<_, Report>(products)
    };
    let prefix = products(&mut children.iter())?;
    let mut suffix = products(&mut children.iter().rev())?;
    suffix.reverse();
    (0..children.len())
      .map(|index| {
        let before = index.checked_sub(1).map(|before| &prefix[before]);
        let after = suffix.get(index + 1);
        let combined = before.into_iter().chain(after).collect_vec();
        self.combine(node, carried, &combined, &[], is_root)
      })
      .collect()
  }

  fn combine(
    &self,
    node: GraphNodeKey,
    carried: &[&Carried],
    combined: &[&Vec<SparseSeqDistribution>],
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
          .chain(combined.iter().map(|combined| KeyedMessage {
            message: &combined[index],
            key: &[],
            no_data: &[],
          }))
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

#[derive(Clone, Copy, Debug)]
pub(crate) struct WalkParams {
  pub(crate) max_radius: usize,
  pub(crate) drop: f64,
  pub(crate) optimize: usize,
}

fn extend_each(keys: &Keys, crossed: &Keys) -> Keys {
  izip!(keys, crossed)
    .map(|(key, crossed)| extend_key(key, crossed))
    .collect()
}

struct Above {
  grandparent: GraphNodeKey,
  edge: GraphEdgeKey,
  outside: Vec<SparseSeqDistribution>,
  keys: Keys,
  carried: Carried,
}

#[derive(Clone, Copy, Debug)]
struct PrunedSite {
  pruned: GraphEdgeKey,
  subtree_root: GraphNodeKey,
  parent: GraphNodeKey,
  above: Option<(GraphNodeKey, GraphEdgeKey)>,
  sibling: GraphNodeKey,
  sibling_edge: GraphEdgeKey,
  binary: bool,
}

impl PrunedSite {
  fn new(graph: &Graph, pruned: GraphEdgeKey) -> Result<Self, Report> {
    let (parent, subtree_root) = graph.edge_endpoints(pruned)?;
    let above = graph.node_parent(parent)?;
    let others = children(graph, parent)?
      .into_iter()
      .filter(|&(child, _)| child != subtree_root)
      .collect_vec();
    let &(sibling, sibling_edge) = others
      .first()
      .ok_or_else(|| make_internal_report!("The parent of the subtree below edge {pruned} has no other child"))?;
    let binary = others.len() == 1;
    if binary && above.is_none() {
      return Err(make_internal_report!(
        "The subtree below edge {pruned} hangs from a root with two children"
      ));
    }
    Ok(Self {
      pruned,
      subtree_root,
      parent,
      above,
      sibling,
      sibling_edge,
      binary,
    })
  }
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

struct Candidate {
  regraft: Regraft,
  frame: GraphNodeKey,
  outside: Carried,
  below: Carried,
  to_frame: Keys,
  arms: Range<usize>,
}

impl Candidate {
  fn of(place: &Place<'_>, regraft: Regraft, arms: Range<usize>) -> Self {
    Self {
      regraft,
      frame: place.frame,
      outside: Carried::of(&place.outside),
      below: Carried::of(&place.below),
      to_frame: place.to_frame.clone(),
      arms,
    }
  }
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct Regraft {
  pub(crate) edge: GraphEdgeKey,
  pub(crate) radius: usize,
  pub(crate) lengths: AttachLengths,
  pub(crate) log_lh: f64,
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

struct Place<'m> {
  edge: GraphEdgeKey,
  radius: usize,
  frame: GraphNodeKey,
  outside: Vec<KeyedMessage<'m>>,
  below: Vec<KeyedMessage<'m>>,
  to_frame: &'m Keys,
  lengths: AttachLengths,
}

type Keys = Vec<Key>;

type Key = Vec<(usize, AsciiChar)>;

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
