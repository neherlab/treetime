use crate::make_internal_report;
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
use treetime_graph::schedule::GraphSchedule;
use treetime_primitives::{AsciiChar, LogLh};
use treetime_utils::interval::range::range_contains;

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
  states: Vec<ProfilePath>,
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
    let schedule = GraphSchedule::new(graph)?;
    let states = parts
      .iter()
      .map(|part| ProfilePath::new(&part.partition, &schedule))
      .collect::<Result<Vec<_>, Report>>()?;
    let root_edges = match schedule.roots() {
      &[root] => match schedule.children(root) {
        &[(_, left), (_, right)] => Some([left, right]),
        _ => None,
      },
      _ => None,
    };
    Ok(Self {
      parts,
      states,
      graph,
      root_edges,
      branch_lengths,
    })
  }

  pub(crate) fn scores(&self, pruned: GraphEdgeKey, params: WalkParams) -> Result<WalkScores, Report> {
    let mut walk = Walk {
      parts: self.parts,
      states: &self.states,
      graph: self.graph,
      root_edges: self.root_edges,
      branch_lengths: self.branch_lengths,
      params,
      site: PrunedSite::new(self.graph, pruned)?,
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
    let domain = walk.domain(&found.regrafts)?;
    Ok(WalkScores {
      regrafts: found.regrafts,
      optimized,
      domain,
    })
  }
}

pub(crate) struct WalkScores {
  pub(crate) regrafts: Vec<Regraft>,
  pub(crate) optimized: Vec<Regraft>,
  /// The nodes whose states or messages the walk read: the ends of every scored
  /// edge, the nodes it passed through toward parsimony targets, and the pruned
  /// site. A move that touches none of them leaves the walk's scores unchanged up
  /// to the global shift of the branch-length and message updates.
  pub(crate) domain: Vec<GraphNodeKey>,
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
  states: &'a [ProfilePath],
  graph: &'a Graph,
  root_edges: Option<[GraphEdgeKey; 2]>,
  branch_lengths: &'a EdgeMap<f64>,
  params: WalkParams,
  site: PrunedSite,
  targets: Option<Targets>,
}

impl<'a> Walk<'a> {
  fn domain(&self, regrafts: &[Regraft]) -> Result<Vec<GraphNodeKey>, Report> {
    let site = self.site;
    let mut domain = BTreeSet::from([site.parent, site.subtree_root, site.sibling]);
    domain.extend(site.above.map(|(grandparent, _)| grandparent));
    for regraft in regrafts {
      let (parent, child) = self.graph.edge_endpoints(regraft.edge)?;
      domain.extend(<[GraphNodeKey; 2]>::from((parent, child)));
    }
    if let Some(targets) = &self.targets {
      domain.extend(targets.leads.iter().copied());
    }
    Ok(domain.into_iter().collect())
  }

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
    for child in children(self.graph, node)? {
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
    for child in children(self.graph, node)?
      .into_iter()
      .filter(|&(_, edge)| edge != from)
    {
      self.reach_child(child, at_node, radius, path, reached)?;
    }
    let Some((grandparent, edge)) = self.graph.node_parent(node)? else {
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
    if self.graph.is_leaf(child) {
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
    found.regrafts.push(regraft);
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

fn children(graph: &Graph, node: GraphNodeKey) -> Result<Vec<(GraphNodeKey, GraphEdgeKey)>, Report> {
  let node = graph
    .get_node(node)
    .ok_or_else(|| make_internal_report!("Node {node} is not in the graph"))?;
  Ok(graph.children_keys_of(node).collect())
}
