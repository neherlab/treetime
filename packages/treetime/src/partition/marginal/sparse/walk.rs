mod parsimony;

use crate::cancel::Cancel;
#[cfg(test)]
use crate::cancel::NoopCancel;
use crate::make_internal_report;
use crate::partition::marginal::reconstruction::SparseReconstruction;
use crate::partition::marginal::sparse::attach::{
  AttachLengths, InsertionKind, KeyedMessage, KeyedSiteTable, combine_keyed, extend_key, optimize_insertion,
  outside_message, propagator,
};
use crate::partition::marginal::sparse::message::{Scale, propagate_raw};
use crate::partition::marginal::sparse::path_states::{Change, ProfilePath};
use crate::partition::marginal::sparse::walk::parsimony::Targets;
use crate::partition::storage::sparse::SparseSeqDistribution;
use eyre::Report;
use itertools::{Itertools, izip};
use ndarray::Array2;
use std::borrow::Cow;

use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_primitives::{AsciiChar, LogLh};

#[cfg(test)]
pub(crate) fn regraft_scores(
  parts: &[SparseReconstruction],
  graph: &Graph,
  branch_lengths: &EdgeMap<f64>,
  pruned: GraphEdgeKey,
  params: WalkParams,
) -> Result<WalkScores, Report> {
  RegraftWalker::new(parts, graph, branch_lengths)?.scores(pruned, params, &NoopCancel)
}

pub(crate) struct RegraftWalker<'a> {
  parts: &'a [SparseReconstruction],
  states: Vec<ProfilePath>,
  graph: &'a Graph,
  root: Option<GraphNodeKey>,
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
      .map(|part| ProfilePath::new(&part.partition, &schedule))
      .collect::<Result<Vec<_>, Report>>()?;
    let root = match schedule.roots() {
      &[root] => Some(root),
      _ => None,
    };
    Ok(Self {
      parts,
      states,
      graph,
      root,
      branch_lengths,
    })
  }

  pub(crate) fn scores(
    &self,
    pruned: GraphEdgeKey,
    params: WalkParams,
    cancel: &dyn Cancel,
  ) -> Result<WalkScores, Report> {
    let site = PrunedSite::new(self.graph, pruned)?;
    let mut walk = Walk {
      cancel,
      parts: self.parts,
      states: &self.states,
      graph: self.graph,
      root_arms: self
        .root
        .map(|root| root_arms(self.graph, root, site))
        .transpose()?
        .flatten(),
      branch_lengths: self.branch_lengths,
      params,
      site,
      targets: None,
    };
    if let Some(slack) = params.slack {
      walk.targets = Some(walk.parsimony_targets(slack)?);
    }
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
      .chain(&found.candidates)
      .map(|candidate| walk.optimize(candidate))
      .collect::<Result<Vec<_>, Report>>()?;
    Ok(WalkScores {
      regrafts: found.regrafts,
      optimized,
    })
  }
}

pub(crate) struct WalkScores {
  pub(crate) regrafts: Vec<Regraft>,
  pub(crate) optimized: Vec<Regraft>,
}

pub(crate) fn prunable(graph: &Graph, pruned: GraphEdgeKey) -> Result<bool, Report> {
  let (parent, _) = graph.edge_endpoints(pruned)?;
  let n_children = children(graph, parent)?.len();
  let min_children = if graph.node_parent(parent)?.is_some() { 2 } else { 3 };
  Ok(n_children >= min_children)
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
  cancel: &'a dyn Cancel,
  parts: &'a [SparseReconstruction],
  states: &'a [ProfilePath],
  graph: &'a Graph,
  root_arms: Option<[RootArm; 2]>,
  branch_lengths: &'a EdgeMap<f64>,
  params: WalkParams,
  site: PrunedSite,
  targets: Option<Targets>,
}

impl<'a> Walk<'a> {
  fn walk_joined_edge(
    &self,
    (grandparent, above_edge): (GraphNodeKey, GraphEdgeKey),
    found: &mut Found,
  ) -> Result<Candidate, Report> {
    let site = self.site;
    let pruned_key = self.crossed(site.pruned, Direction::Up);
    let down_key = self.crossed(site.sibling_edge, Direction::Down);
    let above_key = self.crossed(above_edge, Direction::Up);
    let joined = extend_each(&self.crossed(above_edge, Direction::Down), &down_key);
    let to_sibling = extend_each(&pruned_key, &down_key);
    let outside_messages = self.outside(above_edge)?;
    let outside = izip!(&outside_messages, &joined)
      .map(|(message, key)| unmasked(message, key))
      .collect_vec();
    let (to_parent, to_child) = (self.length(above_edge)?, self.length(site.sibling_edge)?);
    let home = Place {
      edge: site.sibling_edge,
      radius: 0,
      frame: site.sibling,
      outside,
      below: self.below(site.sibling_edge),
      to_frame: &to_sibling,
      lengths: AttachLengths {
        to_parent,
        to_child,
        to_subtree: self.length(site.pruned)?,
      },
    };
    let candidate = self.evaluate(&home, found)?;
    let length = to_parent + to_child;
    let down = Carried(
      izip!(0.., &home.outside)
        .map(|(index, &keyed)| CarriedPart {
          message: propagate_raw(&self.down(index, length), keyed.message),
          key: keyed.key.to_vec(),
          no_data: keyed.no_data.to_vec(),
        })
        .collect(),
    );
    let up_key = extend_each(&self.crossed(site.sibling_edge, Direction::Up), &above_key);
    let up = Carried(
      izip!(0.., &home.below, up_key)
        .map(|(index, &keyed, key)| CarriedPart {
          message: propagate_raw(&self.up(index, length), keyed.message),
          key,
          no_data: keyed.no_data.to_vec(),
        })
        .collect(),
    );

    self.descend(site.sibling, &down, &to_sibling, 1, found)?;
    let to_grandparent = extend_each(&pruned_key, &above_key);
    self.ascend(grandparent, above_edge, Some(&up), &to_grandparent, 1, found)?;
    Ok(candidate)
  }

  fn walk_polytomy(&self, found: &mut Found) -> Result<Candidate, Report> {
    let site = self.site;
    let pruned_key = self.crossed(site.pruned, Direction::Up);
    let crossed = self.crossed(site.sibling_edge, Direction::Down);
    let to_sibling = extend_each(&pruned_key, &crossed);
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
        .map(|(message, key)| unmasked(message, key))
        .collect(),
      below: self.below(site.sibling_edge),
      to_frame: &to_sibling,
      lengths: AttachLengths {
        to_parent: 0.0,
        to_child: self.length(site.sibling_edge)?,
        to_subtree: self.length(site.pruned)?,
      },
    };
    let candidate = self.evaluate(&home, found)?;

    self.ascend(site.parent, site.pruned, None, &pruned_key, 1, found)?;
    Ok(candidate)
  }

  fn below(&self, edge: GraphEdgeKey) -> Vec<KeyedMessage<'_>> {
    self.parts.iter().map(|part| subtree_message(part, edge, &[])).collect()
  }

  fn above(&self, node: GraphNodeKey) -> Result<Option<Above<'a>>, Report> {
    let Some((grandparent, edge)) = self.graph.node_parent(node)? else {
      return Ok(None);
    };
    let outside = self.outside(edge)?;
    let keys = self.crossed(edge, Direction::Down);
    let length = self.length(edge)?;
    let carried = Carried(
      izip!(0.., &outside, keys)
        .map(|(index, outside, key)| CarriedPart {
          message: propagate_raw(&self.down(index, length), outside),
          key,
          no_data: vec![],
        })
        .collect(),
    );
    Ok(Some(Above {
      grandparent,
      edge,
      outside,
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
    if radius > self.params.max_radius || !self.leads_to(node) {
      return Ok(());
    }
    let children = children(self.graph, node)?;
    let behinds = self.behind_each(node, &[incoming], &children, false)?;
    for (&(child, edge), behind) in izip!(&children, behinds) {
      if let Some(behind) = behind {
        self.score_and_continue((child, edge), &behind, to_node, radius, found)?;
      }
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
    if radius > self.params.max_radius || !self.leads_to(node) {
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
    for (&(child, edge), behind) in izip!(&others, behinds) {
      if let Some(behind) = behind {
        self.score_and_continue((child, edge), &behind, to_node, radius, found)?;
      }
    }

    let Some(Above {
      grandparent,
      edge,
      outside,
      carried,
    }) = above
    else {
      return Ok(());
    };
    let (scored, leads) = (self.targets_edge(edge), self.leads_to(grandparent));
    if !scored && !leads {
      return Ok(());
    }
    let below = self.combine(node, up.as_slice(), &[], &others, false)?;
    let length = self.length(edge)?;
    let log_lh = scored
      .then(|| {
        self.score(
          &Place {
            edge,
            radius,
            frame: node,
            outside: izip!(&outside, &carried.0)
              .map(|(message, part)| unmasked(message, &part.key))
              .collect(),
            below: below.iter().map(|message| unmasked(message, &[])).collect(),
            to_frame: to_node,
            lengths: self.midpoint(length)?,
          },
          found,
        )
      })
      .transpose()?
      .map(|regraft| regraft.log_lh);
    if !leads || log_lh.is_some_and(|log_lh| log_lh < found.best - self.params.drop) {
      return Ok(());
    }
    let crossed = self.crossed(edge, Direction::Up);
    let to_grandparent = extend_each(to_node, &crossed);
    let up = Carried(
      izip!(0.., &below, crossed)
        .map(|(index, below, key)| CarriedPart {
          message: propagate_raw(&self.up(index, length), below),
          key,
          no_data: vec![],
        })
        .collect(),
    );
    self.ascend(grandparent, edge, Some(&up), &to_grandparent, radius + 1, found)
  }

  fn score_and_continue(
    &self,
    (child, edge): (GraphNodeKey, GraphEdgeKey),
    behind: &[SparseSeqDistribution],
    to_node: &Keys,
    radius: usize,
    found: &mut Found,
  ) -> Result<(), Report> {
    let crossed = self.crossed(edge, Direction::Down);
    let to_child = extend_each(to_node, &crossed);
    let length = self.length(edge)?;
    let log_lh = self
      .targets_edge(edge)
      .then(|| {
        self.score(
          &Place {
            edge,
            radius,
            frame: child,
            outside: izip!(behind, &crossed)
              .map(|(message, key)| unmasked(message, key))
              .collect(),
            below: self.below(edge),
            to_frame: &to_child,
            lengths: self.midpoint(length)?,
          },
          found,
        )
      })
      .transpose()?
      .map(|regraft| regraft.log_lh);
    if self.graph.is_leaf(child)
      || !self.leads_to(child)
      || log_lh.is_some_and(|log_lh| log_lh < found.best - self.params.drop)
    {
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
    let candidate = self.evaluate(place, found)?;
    let regraft = candidate.regraft;
    found.retain(candidate);
    Ok(regraft)
  }

  fn evaluate(&self, place: &Place<'_>, found: &mut Found) -> Result<Candidate, Report> {
    self.cancel.check()?;
    let tables = izip!(self.parts, self.states, &place.outside, &place.below, place.to_frame)
      .map(|(part, states, &outside, &below, key)| {
        let subtree = subtree_message(part, self.site.pruned, key);
        KeyedSiteTable::new(
          &states.frame(place.frame),
          &[outside, below, subtree],
          &part.partition.alphabet,
        )
      })
      .collect::<Result<Vec<_>, Report>>()?;
    let kind = if place.radius == 0 && !self.site.binary {
      InsertionKind::ExistingPolytomy
    } else {
      InsertionKind::SplitEdge
    };
    let log_lh = izip!(self.parts, &tables)
      .map(|(part, table)| table.log_lh(&table.propagated(part, place.lengths, kind)))
      .sum::<LogLh>()
      .value();
    let regraft = self.finite(Regraft {
      edge: place.edge,
      radius: place.radius,
      lengths: place.lengths,
      log_lh,
    })?;
    found.best = found.best.max(log_lh);
    found.regrafts.push(regraft);
    Ok(Candidate { regraft, tables, kind })
  }

  fn optimize(&self, candidate: &Candidate) -> Result<Regraft, Report> {
    let (lengths, log_lh) =
      optimize_insertion(self.parts, &candidate.tables, candidate.regraft.lengths, candidate.kind)?;
    self.finite(Regraft {
      lengths,
      log_lh: log_lh.value(),
      ..candidate.regraft
    })
  }

  fn finite(&self, regraft: Regraft) -> Result<Regraft, Report> {
    let Regraft {
      edge, radius, log_lh, ..
    } = regraft;
    if log_lh.is_finite() {
      return Ok(regraft);
    }
    let pruned = self.site.pruned;
    Err(make_internal_report!(
      "The log-likelihood of the subtree below edge {pruned} placed on edge {edge} (radius {radius}) is {log_lh}"
    ))
  }

  fn behind_each(
    &self,
    node: GraphNodeKey,
    carried: &[&Carried],
    children: &[(GraphNodeKey, GraphEdgeKey)],
    is_root: bool,
  ) -> Result<Vec<Option<Vec<SparseSeqDistribution>>>, Report> {
    let needed = |&(child, edge): &(GraphNodeKey, GraphEdgeKey)| self.targets_edge(edge) || self.leads_to(child);
    let wanted = children.iter().filter(|child| needed(child)).count();
    if wanted == 0 {
      return Ok(vec![None; children.len()]);
    }
    if wanted <= 3 {
      let unneeded = children.iter().filter(|child| !needed(child)).copied().collect_vec();
      let rest = (unneeded.len() > 1)
        .then(|| self.product(node, &[], &unneeded))
        .transpose()?;
      return children
        .iter()
        .map(|&(child, edge)| {
          if !needed(&(child, edge)) {
            return Ok(None);
          }
          let others = children
            .iter()
            .filter(|&&other| other.0 != child && (rest.is_none() || needed(&other)))
            .copied()
            .collect_vec();
          self
            .combine(node, carried, &[rest.as_ref()], &others, is_root)
            .map(Some)
        })
        .collect();
    }
    let mut suffixes = vec![None];
    for child in children.iter().skip(1).rev() {
      let after = [suffixes.last().and_then(Option::as_ref)];
      suffixes.push(Some(self.product(node, &after, std::slice::from_ref(child))?));
    }
    suffixes.reverse();
    let mut prefix = None;
    let mut behinds = Vec::with_capacity(children.len());
    for (index, (suffix, child)) in izip!(suffixes, children).enumerate() {
      behinds.push(if needed(child) {
        let combined = [prefix.as_ref(), suffix.as_ref()];
        Some(self.combine(node, carried, &combined, &[], is_root)?)
      } else {
        None
      });
      if index + 1 < children.len() {
        prefix = Some(self.product(node, &[prefix.as_ref()], std::slice::from_ref(child))?);
      }
    }
    Ok(behinds)
  }

  fn combine(
    &self,
    node: GraphNodeKey,
    carried: &[&Carried],
    combined: &[Option<&LogProduct>],
    children: &[(GraphNodeKey, GraphEdgeKey)],
    is_root: bool,
  ) -> Result<Vec<SparseSeqDistribution>, Report> {
    self.combine_scaled(node, carried, combined, children, is_root, Scale::Probability)
  }

  fn product(
    &self,
    node: GraphNodeKey,
    combined: &[Option<&LogProduct>],
    children: &[(GraphNodeKey, GraphEdgeKey)],
  ) -> Result<LogProduct, Report> {
    self
      .combine_scaled(node, &[], combined, children, false, Scale::Log)
      .map(LogProduct)
  }

  fn combine_scaled(
    &self,
    node: GraphNodeKey,
    carried: &[&Carried],
    combined: &[Option<&LogProduct>],
    children: &[(GraphNodeKey, GraphEdgeKey)],
    is_root: bool,
    output: Scale,
  ) -> Result<Vec<SparseSeqDistribution>, Report> {
    let child_keys = children
      .iter()
      .map(|&(_, edge)| self.crossed(edge, Direction::Up))
      .collect_vec();
    izip!(0.., self.parts)
      .map(|(index, part)| {
        let backward = &part.edges.backward;
        let messages = carried
          .iter()
          .map(|carried| (carried.0[index].keyed(), Scale::Probability))
          .chain(
            combined
              .iter()
              .flatten()
              .map(|combined| (unmasked(&combined.0[index], &[]), Scale::Log)),
          )
          .chain(children.iter().zip(&child_keys).map(|(&(_, edge), keys)| {
            let keyed = KeyedMessage {
              message: &backward[&edge].msg_from_child,
              key: &keys[index],
              no_data: &backward[&edge].child_no_data,
            };
            (keyed, Scale::Probability)
          }))
          .collect_vec();
        combine_keyed(
          &self.states[index].frame(node),
          &messages,
          is_root.then(|| part.gtr.pi()),
          &part.partition.alphabet,
          output,
        )
      })
      .collect()
  }

  fn outside(&self, edge: GraphEdgeKey) -> Result<Vec<Cow<'a, SparseSeqDistribution>>, Report> {
    self
      .parts
      .iter()
      .map(|part| outside_message(part, self.graph, edge))
      .collect()
  }

  fn crossed(&self, edge: GraphEdgeKey, direction: Direction) -> Keys {
    self
      .states
      .iter()
      .map(|states| {
        direction
          .changes(states.changes(edge))
          .map(|(pos, from, _)| (pos, from))
          .collect()
      })
      .collect()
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
  pub(crate) slack: Option<usize>,
}

#[derive(Clone, Copy)]
enum Direction {
  Down,
  Up,
}

impl Direction {
  fn changes(self, changes: &[Change]) -> impl Iterator<Item = Change> + '_ {
    changes.iter().map(move |&(pos, a, b)| match self {
      Self::Down => (pos, a, b),
      Self::Up => (pos, b, a),
    })
  }
}

fn extend_each(keys: &Keys, crossed: &Keys) -> Keys {
  izip!(keys, crossed)
    .map(|(key, crossed)| extend_key(key, crossed))
    .collect()
}

struct Above<'a> {
  grandparent: GraphNodeKey,
  edge: GraphEdgeKey,
  outside: Vec<Cow<'a, SparseSeqDistribution>>,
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

fn root_arms(graph: &Graph, root: GraphNodeKey, site: PrunedSite) -> Result<Option<[RootArm; 2]>, Report> {
  let arms = children(graph, root)?
    .into_iter()
    .filter(|&(child, _)| child != site.subtree_root)
    .map(|(child, edge)| RootArm {
      edge,
      through: (site.binary && child == site.parent).then_some(site.sibling_edge),
    })
    .collect_vec();
  Ok(match arms.as_slice() {
    &[left, right] => Some([left, right]),
    _ => None,
  })
}

#[derive(Clone, Copy)]
struct RootArm {
  edge: GraphEdgeKey,
  through: Option<GraphEdgeKey>,
}

struct Found {
  regrafts: Vec<Regraft>,
  best: f64,
  candidates: Vec<Candidate>,
  keep: usize,
}

impl Found {
  fn retain(&mut self, candidate: Candidate) {
    let rank = self
      .candidates
      .partition_point(|other| other.regraft.log_lh >= candidate.regraft.log_lh);
    if rank < self.keep {
      self.candidates.insert(rank, candidate);
      self.candidates.truncate(self.keep);
    }
  }
}

struct Candidate {
  regraft: Regraft,
  tables: Vec<KeyedSiteTable>,
  kind: InsertionKind,
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct Regraft {
  pub(crate) edge: GraphEdgeKey,
  pub(crate) radius: usize,
  pub(crate) lengths: AttachLengths,
  pub(crate) log_lh: f64,
}

struct LogProduct(Vec<SparseSeqDistribution>);

struct Carried(Vec<CarriedPart>);

struct CarriedPart {
  message: SparseSeqDistribution,
  key: Key,
  no_data: Vec<(usize, usize)>,
}

impl CarriedPart {
  fn keyed(&self) -> KeyedMessage<'_> {
    KeyedMessage {
      message: &self.message,
      key: &self.key,
      no_data: &self.no_data,
    }
  }
}

fn unmasked<'a>(message: &'a SparseSeqDistribution, key: &'a [(usize, AsciiChar)]) -> KeyedMessage<'a> {
  KeyedMessage {
    message,
    key,
    no_data: &[],
  }
}

fn subtree_message<'a>(
  part: &'a SparseReconstruction,
  edge: GraphEdgeKey,
  key: &'a [(usize, AsciiChar)],
) -> KeyedMessage<'a> {
  let backward = &part.edges.backward[&edge];
  KeyedMessage {
    message: &backward.msg_to_parent,
    key,
    no_data: &backward.child_no_data,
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
