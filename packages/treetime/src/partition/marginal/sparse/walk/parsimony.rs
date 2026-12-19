use crate::partition::marginal::sparse::walk::{Direction, Key, RootArm, Walk};
use eyre::Report;
use itertools::izip;
use std::collections::BTreeSet;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::node::GraphNodeKey;
use treetime_utils::interval::range::range_contains;

impl Walk<'_> {
  pub(super) fn targets_edge(&self, edge: GraphEdgeKey) -> bool {
    self
      .targets
      .as_ref()
      .is_none_or(|targets| targets.edges.contains(&edge))
  }

  pub(super) fn leads_to(&self, node: GraphNodeKey) -> bool {
    self
      .targets
      .as_ref()
      .is_none_or(|targets| targets.leads.contains(&node))
  }

  pub(super) fn parsimony_targets(&self, slack: usize) -> Result<Targets, Report> {
    let site = self.site;
    let at_parent = self.cross(&vec![vec![]; self.parts.len()], site.pruned, Direction::Up);
    let mut reached = vec![];
    let home = match site.above {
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
        self
          .root_pair_cost(&at_grandparent, above_edge)
          .unwrap_or_else(|| differ_from_both(&at_grandparent, &at_sibling))
      },
      _ => {
        self.reach_above(
          site.parent,
          site.pruned,
          &at_parent,
          1,
          &mut vec![site.parent],
          &mut reached,
        )?;
        match (site.above, self.root_arms) {
          (None, Some(arms)) => self.pair_cost(&at_parent, arms),
          _ => cost(&at_parent),
        }
      },
    };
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
    let Some((grandparent, edge)) = self.tree.parents(node).first().copied() else {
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
            Err(index) => {
              if !range_contains(no_data, pos) {
                crossed.insert(index, (pos, from));
              }
            },
          }
        }
        crossed
      })
      .collect()
  }

  fn edge_cost(&self, at_node: &Diffs, edge: GraphEdgeKey) -> usize {
    if let Some(cost) = self.root_pair_cost(at_node, edge) {
      return cost;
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

  fn root_pair_cost(&self, at_root: &Diffs, edge: GraphEdgeKey) -> Option<usize> {
    self
      .root_arms
      .filter(|arms| arms.iter().any(|arm| arm.edge == edge))
      .map(|arms| self.pair_cost(at_root, arms))
  }

  fn pair_cost(&self, at_root: &Diffs, arms: [RootArm; 2]) -> usize {
    let [left, right] = arms.map(|arm| {
      let at_arm = self.cross(at_root, arm.edge, Direction::Down);
      match arm.through {
        Some(through) => self.cross(&at_arm, through, Direction::Down),
        None => at_arm,
      }
    });
    differ_from_both(&left, &right)
  }
}

#[derive(Default)]
pub(super) struct Targets {
  edges: BTreeSet<GraphEdgeKey>,
  pub(super) leads: BTreeSet<GraphNodeKey>,
}

fn cost(diffs: &Diffs) -> usize {
  diffs.iter().map(Vec::len).sum()
}

fn differ_from_both(left: &Diffs, right: &Diffs) -> usize {
  izip!(left, right)
    .map(|(a, b)| {
      a.iter()
        .filter(|&&(pos, _)| b.binary_search_by_key(&pos, |&(at, _)| at).is_ok())
        .count()
    })
    .sum()
}

type Diffs = Vec<Key>;

struct Reach {
  edge: GraphEdgeKey,
  cost: usize,
  path: Vec<GraphNodeKey>,
}
