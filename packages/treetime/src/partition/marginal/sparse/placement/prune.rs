//! Descendant coverage with the surviving Fitch gaps held fixed.
//! A stable mask says nothing about the stability of the posterior.
use super::super::alignment_indels::compose_fitch_chain;
use crate::hacks::fix_branch_length::fix_branch_length;
use crate::partition::assembly::AlignmentGroup;
use crate::partition::marginal::reconstruction::SparseReconstruction;
use crate::partition::storage::sparse::SparseEdgeObs;
use eyre::{OptionExt, Report, ensure};
use std::collections::BTreeMap;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::key_map::EdgeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::TreeSchedule;
use treetime_utils::interval::range_difference::range_difference;
use treetime_utils::interval::range_intersection::range_intersection_iter;
use treetime_utils::interval::range_union::range_union_iter;

pub(super) struct Suppression {
  pub(super) above: GraphNodeKey,
  pub(super) upper: GraphEdgeKey,
  pub(super) below: GraphNodeKey,
  pub(super) lower: GraphEdgeKey,
}

impl Suppression {
  // Preserve the two fitted histories for the stay. Compose before
  // splitting so an event crossing a partition boundary stays intact.
  pub(super) fn histories(
    &self,
    fits: &[SparseReconstruction],
    groups: &[AlignmentGroup],
  ) -> Result<Vec<SparseEdgeObs>, Report> {
    let mut result = vec![SparseEdgeObs::default(); fits.len()];
    for group in groups {
      let edges = compose_fitch_chain(group, fits, self.upper, self.lower, self.below)?;
      for (index, edge) in group.partitions.iter().copied().zip(edges) {
        result[index] = edge;
      }
    }
    Ok(result)
  }
}

pub(super) struct Prune {
  pub(super) fork: GraphNodeKey,
  pub(super) stem: GraphEdgeKey,
  pub(super) suppressed: Option<Suppression>,
}

impl Prune {
  pub(super) fn new(schedule: &TreeSchedule<'_>, detached: GraphNodeKey) -> Result<Self, Report> {
    let (fork, stem) = schedule.parent(detached).ok_or_eyre("Cannot prune the root")?;
    let siblings = schedule.children(fork);
    ensure!(siblings.len() >= 2, "Cannot prune from a unary fork");
    let suppressed = if siblings.len() == 2 {
      let (above, upper) = schedule.parent(fork).ok_or_eyre("Cannot suppress the root")?;
      let &(below, lower) = siblings
        .iter()
        .find(|(_, edge)| *edge != stem)
        .ok_or_eyre("Missing sibling")?;
      Some(Suppression {
        above,
        upper,
        below,
        lower,
      })
    } else {
      None
    };
    Ok(Self { fork, stem, suppressed })
  }

  pub(super) fn coverage<'a>(
    &self,
    fit: &'a SparseReconstruction,
    schedule: &TreeSchedule<'_>,
  ) -> Result<Coverage<'a>, Report> {
    ensure!(fit.partition.inheritance.is_all(), "SPR requires an ordinary tree");
    let mut view = Coverage {
      fit,
      changed: BTreeMap::new(),
    };
    let mut key = self.suppressed.as_ref().map_or(self.fork, |s| s.above);
    loop {
      let children = schedule.children(key).iter().filter_map(|&(child, edge)| {
        if edge == self.stem {
          return None;
        }
        let child = match &self.suppressed {
          Some(s) if edge == s.upper => s.below,
          _ => child,
        };
        Some(view.missing(child))
      });
      let absent = range_intersection_iter(children).collect::<Vec<_>>();
      let ranges = &fit.partition.obs_nodes[&key].ranges;
      let missing = range_union_iter([&absent, &ranges.gaps].into_iter()).collect::<Vec<_>>();
      if missing == ranges.non_char {
        break;
      }
      view.changed.insert(key, missing);
      let Some((parent, _)) = schedule.parent(key) else { break };
      key = parent;
    }
    Ok(view)
  }

  pub(super) fn parent(
    &self,
    schedule: &TreeSchedule<'_>,
    lengths: &EdgeMap<f64>,
    total_length: usize,
    key: GraphNodeKey,
  ) -> Option<(GraphNodeKey, f64)> {
    let (parent, edge) = schedule.parent(key)?;
    if edge == self.stem {
      return None;
    }
    if let Some(s) = &self.suppressed {
      if edge == s.lower {
        return Some((
          s.above,
          fix_branch_length(total_length, lengths[&s.upper] + lengths[&s.lower]),
        ));
      }
      if edge == s.upper {
        return None;
      }
    }
    Some((parent, fix_branch_length(total_length, lengths[&edge])))
  }
}

pub(super) struct Coverage<'a> {
  fit: &'a SparseReconstruction,
  changed: BTreeMap<GraphNodeKey, Vec<(usize, usize)>>,
}

impl Coverage<'_> {
  pub(super) fn missing(&self, key: GraphNodeKey) -> &Vec<(usize, usize)> {
    self
      .changed
      .get(&key)
      .unwrap_or_else(|| &self.fit.partition.obs_nodes[&key].ranges.non_char)
  }
}

// The split replaces the first edge. Only subsequent edges contribute
// distance to its parent. A gap there or above terminates the component.
pub(super) fn recovery_sources<'a>(
  mut key: GraphNodeKey,
  mut remaining: Vec<(usize, usize)>,
  parent: impl Fn(GraphNodeKey) -> Option<(GraphNodeKey, f64)>,
  missing: impl Fn(GraphNodeKey) -> &'a [(usize, usize)],
  fit: &SparseReconstruction,
  mut visit: impl FnMut(GraphNodeKey, f64, &[(usize, usize)]) -> Result<(), Report>,
) -> Result<(), Report> {
  let child = key;
  let mut distance = 0.;
  while !remaining.is_empty() {
    let Some((above, length)) = parent(key) else { break };
    if key != child {
      distance += length;
    }
    key = above;
    remaining = range_difference(&remaining, &fit.partition.obs_nodes[&key].ranges.gaps);
    let covered = range_difference(&remaining, missing(key));
    if !covered.is_empty() {
      visit(key, distance, &covered)?;
      remaining = range_difference(&remaining, &covered);
    }
  }
  Ok(())
}

#[cfg(test)]
mod tests {
  use super::*;
  use crate::test_utils::{find_node_key_by_name, make_nonuniform_gtr, run_sparse_marginal_with_newick};
  use treetime_graph::schedule::GraphSchedule;
  use treetime_io::nwk::nwk_read;

  #[test]
  fn binary_and_retained_forks_match_remaining_tree() -> Result<(), Report> {
    let model = make_nonuniform_gtr()?;
    let data = ">A\nNNANNA\n>B\nNNANNN\n>C\nNAANNN\n>D\nAAAAAA\n";
    let remaining = "(((A:0.2,B:0.1)U:0.1,C:0.1)V:0.1,D:0.1)R;";
    let (_, rebuilt) = run_sparse_marginal_with_newick(remaining, data, &model)?;
    let reference = nwk_read(remaining.as_bytes())?;
    for original in [
      "((((A:0.1,S:0.1)X:0.1,B:0.1)U:0.1,C:0.1)V:0.1,D:0.1)R;",
      "(((A:0.2,B:0.1,S:0.1)U:0.1,C:0.1)V:0.1,D:0.1)R;",
    ] {
      let (_, fit) = run_sparse_marginal_with_newick(original, &format!("{data}>S\nAAAAAA\n"), &model)?;
      let parsed = nwk_read(original.as_bytes())?;
      let schedule = GraphSchedule::new(&parsed.graph)?.into_tree()?;
      let key = |name| find_node_key_by_name(&parsed.graph, &parsed.names, name).unwrap();
      let prune = Prune::new(&schedule, key("S"))?;
      let view = prune.coverage(&fit, &schedule)?;
      assert_eq!(view.changed.len(), 2);
      assert_eq!(view.changed[&key("U")], [(0, 2), (3, 5)]);
      assert_eq!(view.changed[&key("V")], [(0, 1), (3, 5)]);
      for name in ["A", "B", "C", "D", "U", "V", "R"] {
        let other = find_node_key_by_name(&reference.graph, &reference.names, name).unwrap();
        assert_eq!(view.missing(key(name)), rebuilt.counts.as_ref().unwrap().missing(other));
      }
      let lengths = crate::branch_lengths::branch_lengths_or_zero(&parsed.branch_lengths);
      let mut sources = Vec::new();
      recovery_sources(
        key("A"),
        view.missing(key("A")).clone(),
        |node| prune.parent(&schedule, &lengths, fit.partition.total_length, node),
        |node| view.missing(node),
        &fit,
        |ancestor, distance, ranges| {
          sources.push((ancestor, distance, ranges.to_vec()));
          Ok(())
        },
      )?;
      assert_eq!(
        sources,
        [(key("V"), 0.1, vec![(1, 2)]), (key("R"), 0.2, vec![(0, 1), (3, 5)])]
      );
      assert!(fit.counts.as_ref().unwrap().missing(key("U")).is_empty());
    }
    Ok(())
  }

  #[test]
  fn independent_insertion_survives_suppression() -> Result<(), Report> {
    let tree = "((A:0.1,S:0.1)X:0.1,B:0.1,C:0.1)R;";
    let (_, fit) = run_sparse_marginal_with_newick(
      tree,
      ">A\nACGT\n>S\n---T\n>B\n---T\n>C\n---T\n",
      &make_nonuniform_gtr()?,
    )?;
    let parsed = nwk_read(tree.as_bytes())?;
    let schedule = GraphSchedule::new(&parsed.graph)?.into_tree()?;
    let key = |name| find_node_key_by_name(&parsed.graph, &parsed.names, name).unwrap();
    let prune = Prune::new(&schedule, key("S"))?;
    let view = prune.coverage(&fit, &schedule)?;
    assert!(view.changed.is_empty());
    assert_eq!(view.missing(key("R")), &[(0, 3)]);
    let suppression = prune.suppressed.unwrap();
    let merged = suppression.histories(
      std::slice::from_ref(&fit),
      &super::super::super::alignment_indels::sparse_alignment_groups(std::slice::from_ref(&fit))?,
    )?;
    let events = &merged[0].indels;
    assert_eq!(events.len(), 1);
    assert!(!events[0].is_deletion());
    assert_eq!(events[0].range, (0, 3));
    assert_eq!(events[0].seq, fit.partition.obs_edges[&suppression.lower].indels[0].seq);
    Ok(())
  }
}
