#[cfg(test)]
mod benchmark;
#[cfg(test)]
pub(super) mod local;

use crate::make_internal_report;
use crate::optimize::params::RegraftSettings;
use crate::partition::marginal::reconstruction::SparseReconstruction;
use crate::partition::marginal::sparse::attach::{
  AttachLengths, InsertionKind, KeyedMessage, KeyedSiteTable, combine_keyed, extend_key, optimize_insertion,
  outside_message, propagator,
};
use crate::partition::marginal::sparse::message::propagate_raw;
use crate::partition::marginal::sparse::path_states::{Change, ProfilePath};
use crate::partition::storage::sparse::SparseSeqDistribution;
use eyre::Report;
use itertools::{Itertools, izip};
use ndarray::Array2;
use std::borrow::Cow;
use std::collections::BTreeSet;

use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::{GraphSchedule, TreeSchedule};
use treetime_primitives::{AsciiChar, LogLh};
use treetime_utils::interval::range::range_contains;

#[cfg(test)]
pub(crate) fn regraft_scores(
  parts: &[SparseReconstruction],
  graph: &Graph,
  branch_lengths: &EdgeMap<f64>,
  pruned: GraphEdgeKey,
  params: RegraftSettings,
) -> Result<WalkScores, Report> {
  let mut found = Found {
    trace: Some(WalkScores::default()),
    ..Found::new(params.optimize)
  };
  RegraftWalker::new(parts, graph, branch_lengths)?.search(pruned, params, &mut found)?;
  found
    .trace
    .ok_or_else(|| make_internal_report!("Missing regraft trace"))
}

pub(crate) struct RegraftWalker<'a> {
  parts: &'a [SparseReconstruction],
  states: Vec<ProfilePath>,
  pub(super) tree: TreeSchedule<'a>,
  graph: &'a Graph,
  root_edges: Option<[GraphEdgeKey; 2]>,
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
    let tree = GraphSchedule::new(graph)?.into_tree()?;
    let states = parts
      .iter()
      .map(|part| ProfilePath::new(&part.partition, tree.schedule()))
      .collect::<Result<Vec<_>, Report>>()?;
    let root_edges = match tree.children(tree.root()) {
      &[(_, left), (_, right)] => Some([left, right]),
      _ => None,
    };
    Ok(Self {
      parts,
      states,
      tree,
      graph,
      root_edges,
      branch_lengths,
    })
  }

  pub(super) fn scores(&self, pruned: GraphEdgeKey, params: RegraftSettings) -> Result<WalkResult, Report> {
    self.search(pruned, params, &mut Found::new(params.optimize))
  }

  fn search(&self, pruned: GraphEdgeKey, params: RegraftSettings, found: &mut Found) -> Result<WalkResult, Report> {
    let mut walk = Walk {
      parts: self.parts,
      states: &self.states,
      tree: &self.tree,
      root_edges: self.root_edges,
      branch_lengths: self.branch_lengths,
      params,
      site: PrunedSite::new(self.graph, self.tree.schedule(), pruned)?,
      targets: None,
    };
    if let Some(slack) = params.slack {
      walk.targets = Some(walk.parsimony_targets(slack)?);
    }
    let home = match walk.site.above {
      Some(above) if walk.site.binary => walk.walk_joined_edge(above, found)?,
      _ => walk.walk_polytomy(found)?,
    };

    let optimized_home = walk.optimize(&home)?;
    #[cfg(test)]
    if let Some(trace) = &mut found.trace {
      trace.optimized.push(optimized_home);
    }
    let mut best: Option<Regraft> = None;
    for candidate in &found.candidates {
      let optimized = walk.optimize(candidate)?;
      #[cfg(test)]
      if let Some(trace) = &mut found.trace {
        trace.optimized.push(optimized);
      }
      if best.is_none_or(|prev| optimized.log_lh.total_cmp(&prev.log_lh).is_ge()) {
        best = Some(optimized);
      }
    }
    Ok(WalkResult {
      places: found.places,
      start: home.regraft.log_lh,
      optimized_home: optimized_home.log_lh,
      best,
    })
  }
}

pub(super) struct WalkResult {
  pub(super) places: usize,
  pub(super) start: f64,
  pub(super) optimized_home: f64,
  pub(super) best: Option<Regraft>,
}

#[cfg(test)]
#[derive(Default)]
pub(crate) struct WalkScores {
  pub(crate) regrafts: Vec<Regraft>,
  pub(crate) optimized: Vec<Regraft>,
}

pub(crate) fn prunable(graph: &Graph, pruned: GraphEdgeKey) -> Result<bool, Report> {
  let (parent, _) = graph.edge_endpoints(pruned)?;
  Ok(graph.node_parent(parent)?.is_some() || GraphSchedule::new(graph)?.children(parent).len() > 2)
}

pub(crate) fn apply_regraft(
  graph: &mut Graph,
  branch_lengths: &mut EdgeMap<f64>,
  pruned: GraphEdgeKey,
  regraft: &Regraft,
) -> Result<(), Report> {
  let site = PrunedSite::new(graph, &GraphSchedule::new(graph)?, pruned)?;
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
  states: &'a [ProfilePath],
  tree: &'a TreeSchedule<'a>,
  root_edges: Option<[GraphEdgeKey; 2]>,
  branch_lengths: &'a EdgeMap<f64>,
  params: RegraftSettings,
  site: PrunedSite,
  targets: Option<Targets>,
}

impl<'a> Walk<'a> {
  fn targets_edge(&self, edge: GraphEdgeKey) -> bool {
    self
      .targets
      .as_ref()
      .is_none_or(|targets| targets.edges.contains(&edge))
  }

  fn leads_to(&self, node: GraphNodeKey) -> bool {
    self
      .targets
      .as_ref()
      .is_none_or(|targets| targets.leads.contains(&node))
  }

  fn parsimony_targets(&self, slack: usize) -> Result<Targets, Report> {
    let site = self.site;
    let at_parent = self.cross(&vec![vec![]; self.parts.len()], site.pruned, Direction::Up);
    let home = cost(&at_parent);
    let mut reached = vec![];
    match site.above {
      Some((grandparent, above_edge)) if site.binary => {
        let at_sibling = self.cross(&at_parent, site.sibling_edge, Direction::Down);
        self.reach_below(site.sibling, &at_sibling, 1, &mut vec![site.sibling], &mut reached)?;
        let at_grandparent = self.cross(&at_parent, above_edge, Direction::Up);
        self.reach_above(
          grandparent,
          above_edge,
          &at_grandparent,
          1,
          &mut vec![grandparent],
          &mut reached,
        )?;
      },
      _ => self.reach_above(
        site.parent,
        site.pruned,
        &at_parent,
        1,
        &mut vec![site.parent],
        &mut reached,
      )?,
    }
    let best = reached.iter().map(|reach| reach.cost).fold(home, usize::min);
    let mut targets = Targets::default();
    for reach in reached
      .into_iter()
      .filter(|reach| reach.cost <= best.saturating_add(slack))
    {
      targets.edges.insert(reach.edge);
      targets.leads.extend(reach.path);
    }
    Ok(targets)
  }

  fn reach_below(
    &self,
    node: GraphNodeKey,
    at_node: &Diffs,
    radius: usize,
    path: &mut Vec<GraphNodeKey>,
    reached: &mut Vec<Reach>,
  ) -> Result<(), Report> {
    if radius > self.params.max_radius {
      return Ok(());
    }
    for &child in self.tree.children(node) {
      self.reach_child(child, at_node, radius, path, reached)?;
    }
    Ok(())
  }

  fn reach_above(
    &self,
    node: GraphNodeKey,
    from: GraphEdgeKey,
    at_node: &Diffs,
    radius: usize,
    path: &mut Vec<GraphNodeKey>,
    reached: &mut Vec<Reach>,
  ) -> Result<(), Report> {
    if radius > self.params.max_radius {
      return Ok(());
    }
    for child in self
      .tree
      .children(node)
      .iter()
      .copied()
      .filter(|&(_, edge)| edge != from)
    {
      self.reach_child(child, at_node, radius, path, reached)?;
    }
    let Some((grandparent, edge)) = self.tree.parent(node) else {
      return Ok(());
    };
    let at_grandparent = self.cross(at_node, edge, Direction::Up);
    reached.push(Reach {
      edge,
      cost: self.edge_cost(&at_grandparent, edge),
      path: path.clone(),
    });
    path.push(grandparent);
    self.reach_above(grandparent, edge, &at_grandparent, radius + 1, path, reached)?;
    path.pop();
    Ok(())
  }

  fn reach_child(
    &self,
    (child, edge): (GraphNodeKey, GraphEdgeKey),
    at_node: &Diffs,
    radius: usize,
    path: &mut Vec<GraphNodeKey>,
    reached: &mut Vec<Reach>,
  ) -> Result<(), Report> {
    reached.push(Reach {
      edge,
      cost: self.edge_cost(at_node, edge),
      path: path.clone(),
    });
    if self.tree.children(child).is_empty() {
      return Ok(());
    }
    let at_child = self.cross(at_node, edge, Direction::Down);
    path.push(child);
    self.reach_below(child, &at_child, radius + 1, path, reached)?;
    path.pop();
    Ok(())
  }

  fn cross(&self, diffs: &Diffs, edge: GraphEdgeKey, direction: Direction) -> Diffs {
    izip!(self.parts, diffs, self.states)
      .map(|(part, diff, states)| {
        let no_data = &part.edges.backward[&self.site.pruned].child_no_data;
        let mut crossed = diff.clone();
        for (pos, from, to) in direction.changes(states.changes(edge)) {
          match crossed.binary_search_by_key(&pos, |&(at, _)| at) {
            Ok(index) if crossed[index].1 == to => {
              crossed.remove(index);
            },
            Ok(_) => {},
            Err(index) if !range_contains(no_data, pos) => {
              crossed.insert(index, (pos, from));
            },
            Err(_) => {},
          }
        }
        crossed
      })
      .collect()
  }

  fn edge_cost(&self, at_node: &Diffs, edge: GraphEdgeKey) -> usize {
    if let Some(edges) = self.root_edges
      && edges.contains(&edge)
    {
      let [left, right] = edges.map(|e| self.cross(at_node, e, Direction::Down));
      return izip!(left, right)
        .map(|(a, b)| {
          a.iter()
            .filter(|&&(pos, _)| b.binary_search_by_key(&pos, |&(at, _)| at).is_ok())
            .count()
        })
        .sum();
    }
    izip!(at_node, self.states)
      .map(|(diff, states)| {
        let joined = states
          .changes(edge)
          .iter()
          .copied()
          .filter(|&(pos, _, to)| {
            diff
              .binary_search_by_key(&pos, |&(at, _)| at)
              .is_ok_and(|index| diff[index].1 == to)
          })
          .count();
        diff.len() - joined
      })
      .sum()
  }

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
    let outside_messages = self.outside(grandparent, above_edge)?;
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
    let others = self
      .tree
      .children(site.parent)
      .iter()
      .copied()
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
    let Some((grandparent, edge)) = self.tree.parent(node) else {
      return Ok(None);
    };
    let outside = self.outside(grandparent, edge)?;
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
    self.visit_children(node, &[incoming], self.tree.children(node), to_node, radius, found)
  }

  fn visit_children(
    &self,
    node: GraphNodeKey,
    carried: &[&Carried],
    children: &[(GraphNodeKey, GraphEdgeKey)],
    to_node: &Keys,
    radius: usize,
    found: &mut Found,
  ) -> Result<(), Report> {
    let behinds = self.behind_each(node, carried, children, node == self.tree.root())?;
    for (&child, behind) in izip!(children, behinds) {
      if let Some(behind) = behind {
        self.score_and_continue(child, &behind, to_node, radius, found)?;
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
    let others = self
      .tree
      .children(node)
      .iter()
      .copied()
      .filter(|&(_, edge)| edge != from)
      .collect_vec();
    let above = self.above(node)?;
    let carried = up
      .into_iter()
      .chain(above.as_ref().map(|above| &above.carried))
      .collect_vec();
    self.visit_children(node, &carried, &others, to_node, radius, found)?;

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
    if self.tree.children(child).is_empty()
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
    let regraft = Regraft {
      edge: place.edge,
      radius: place.radius,
      lengths: place.lengths,
      log_lh,
    };
    found.best = found.best.max(log_lh);
    found.places += 1;
    #[cfg(test)]
    if let Some(trace) = &mut found.trace {
      trace.regrafts.push(regraft);
    }
    Ok(Candidate { regraft, tables, kind })
  }

  fn optimize(&self, candidate: &Candidate) -> Result<Regraft, Report> {
    let (lengths, log_lh) =
      optimize_insertion(self.parts, &candidate.tables, candidate.regraft.lengths, candidate.kind)?;
    Ok(Regraft {
      lengths,
      log_lh: log_lh.value(),
      ..candidate.regraft
    })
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
        .then(|| self.combine(node, &[], &[], &unneeded, false))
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
            .combine(node, carried, &[rest.as_deref()], &others, is_root)
            .map(Some)
        })
        .collect();
    }
    let mut behinds = vec![None; children.len()];
    for index in (1..children.len()).rev() {
      let suffix = [behinds[index].as_deref()];
      behinds[index - 1] = Some(self.combine(node, &[], &suffix, &children[index..=index], false)?);
    }
    let mut prefix = None;
    for (index, (slot, child)) in behinds.iter_mut().zip(children).enumerate() {
      *slot = if needed(child) {
        let combined = [prefix.as_deref(), slot.as_deref()];
        Some(self.combine(node, carried, &combined, &[], is_root)?)
      } else {
        None
      };
      if index + 1 < children.len() {
        prefix = Some(self.combine(node, &[], &[prefix.as_deref()], std::slice::from_ref(child), false)?);
      }
    }
    Ok(behinds)
  }

  fn combine(
    &self,
    node: GraphNodeKey,
    carried: &[&Carried],
    combined: &[Option<&[SparseSeqDistribution]>],
    children: &[(GraphNodeKey, GraphEdgeKey)],
    is_root: bool,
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
          .map(|carried| carried.0[index].keyed())
          .chain(
            combined
              .iter()
              .flatten()
              .map(|combined| unmasked(&combined[index], &[])),
          )
          .chain(children.iter().zip(&child_keys).map(|(&(_, edge), keys)| KeyedMessage {
            message: &backward[&edge].msg_from_child,
            key: &keys[index],
            no_data: &backward[&edge].child_no_data,
          }))
          .collect_vec();
        combine_keyed(
          &self.states[index].frame(node),
          &messages,
          is_root.then(|| part.gtr.pi()),
          &part.partition.alphabet,
        )
      })
      .collect()
  }

  fn outside(&self, parent: GraphNodeKey, edge: GraphEdgeKey) -> Result<Vec<Cow<'a, SparseSeqDistribution>>, Report> {
    self
      .parts
      .iter()
      .map(|part| outside_message(part, parent, edge))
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

#[derive(Default)]
struct Targets {
  edges: BTreeSet<GraphEdgeKey>,
  leads: BTreeSet<GraphNodeKey>,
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

fn cost(diffs: &Diffs) -> usize {
  diffs.iter().map(Vec::len).sum()
}

type Diffs = Vec<Key>;

struct Reach {
  edge: GraphEdgeKey,
  cost: usize,
  path: Vec<GraphNodeKey>,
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
  fn new(graph: &Graph, schedule: &GraphSchedule<'_>, pruned: GraphEdgeKey) -> Result<Self, Report> {
    let (parent, subtree_root) = graph.edge_endpoints(pruned)?;
    let above = graph.node_parent(parent)?;
    let children = schedule.children(parent);
    let &(sibling, sibling_edge) = children
      .iter()
      .find(|&&(_, edge)| edge != pruned)
      .ok_or_else(|| make_internal_report!("The parent of the subtree below edge {pruned} has no other child"))?;
    let binary = children.len() == 2;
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
  places: usize,
  #[cfg(test)]
  trace: Option<WalkScores>,
  best: f64,
  candidates: Vec<Candidate>,
  keep: usize,
}

impl Found {
  fn new(keep: usize) -> Self {
    Self {
      places: 0,
      #[cfg(test)]
      trace: None,
      best: f64::NEG_INFINITY,
      candidates: vec![],
      keep,
    }
  }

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
