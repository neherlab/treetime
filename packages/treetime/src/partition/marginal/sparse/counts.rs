//! Reference counts depend on the Fitch labels and coverage, never on branch lengths.
//! Every partial group is a union of intervals between endpoints of missing runs.
//! Store their compositions in a persistent segment tree. An edge copies only the
//! paths to intervals with changed labels. All other intervals share the parent rows.
use super::message::GroupSpec;
use super::partition::PartitionMarginalSparse;
use super::path_states::{Change, ProfilePath};
use crate::cancel::Cancel;
use crate::partition::storage::sparse::INLINE_STATES;
use crate::seq::composition::Composition;
use eyre::Report;
use smallvec::{SmallVec, smallvec};
use std::sync::Arc;
use treetime_graph::key_map::NodeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_utils::{make_internal_error, make_internal_report};

pub(super) type Counts = SmallVec<[usize; INLINE_STATES]>;

#[derive(Debug)]
pub(in crate::partition::marginal) struct FitchCounts {
  pub(super) states: ProfilePath,
  tree: CountTree,
  nodes: NodeMap<NodeCounts>,
}

#[derive(Debug)]
struct NodeCounts {
  root: usize,
  missing: Vec<(usize, usize)>,
  observed: Composition,
}

impl FitchCounts {
  pub(super) fn prepare(
    partition: &PartitionMarginalSparse,
    schedule: &GraphSchedule<'_>,
    previous: Option<Arc<Self>>,
    cancel: &dyn Cancel,
  ) -> Result<Arc<Self>, Report> {
    let states = ProfilePath::new(partition, schedule)?;
    if let Some(old) = previous
      && old.states == states
      && partition.obs_nodes.iter().all(|(key, obs)| {
        old
          .nodes
          .get(key)
          .is_some_and(|node| node.missing == obs.ranges.non_char)
      })
    {
      return Ok(old);
    }

    Self::build(partition, schedule, states, cancel)
  }

  pub(super) fn build(
    partition: &PartitionMarginalSparse,
    schedule: &GraphSchedule<'_>,
    states: ProfilePath,
    cancel: &dyn Cancel,
  ) -> Result<Arc<Self>, Report> {
    let inheritance = &partition.inheritance;
    // Resolved internal gaps remain absent even when there is an independent
    // insertion further down. They also define boundaries for shared rows.
    let mut cuts = Vec::new();
    for obs in partition.obs_nodes.values() {
      for &range in &obs.ranges.non_char {
        cuts.extend(<[usize; 2]>::from(range));
      }
    }
    cuts.retain(|&x| x > 0 && x < partition.length);
    cuts.sort_unstable();
    cuts.dedup();
    let mut tree = CountTree::default();
    let base = tree.build(&states, 0, partition.length, &cuts);
    let mut nodes = NodeMap::<NodeCounts>::new();
    for &key in schedule.preorder() {
      let Some(obs) = partition.obs_nodes.get(key) else {
        continue;
      };
      let ranges = &obs.ranges.non_char;
      cancel.check()?;
      let root = match inheritance.parent(schedule, key) {
        Some((_, parent, edge)) => tree.edited(&states, nodes[&parent].root, states.changes(edge))?,
        None => base,
      };
      let mut observed = states.frame(key).composition().clone();
      if !ranges.is_empty() {
        let mut absent = tree.empty_counts();
        for &(start, end) in ranges {
          tree.add(root, start, end, &mut absent)?;
        }
        for (c, n) in partition.alphabet.canonical().zip(absent) {
          observed.adjust_count(c, -isize::try_from(n)?);
        }
      }
      nodes.insert(
        key,
        NodeCounts {
          root,
          missing: ranges.clone(),
          observed,
        },
      );
    }
    Ok(Arc::new(Self { states, tree, nodes }))
  }

  pub(super) fn missing(&self, key: GraphNodeKey) -> &[(usize, usize)] {
    &self.nodes[&key].missing
  }

  pub(super) fn observed(&self, key: GraphNodeKey) -> &Composition {
    &self.nodes[&key].observed
  }

  /// Folding may change the groups and the list of explicit positions.
  /// Subtract these positions using the current message's reference labels.
  pub(super) fn groups<'a, I: Iterator<Item = treetime_primitives::AsciiChar> + 'a>(
    &'a self,
    key: GraphNodeKey,
    specs: impl Iterator<Item = GroupSpec> + 'a,
    listed: impl Fn(usize, usize) -> I + 'a,
  ) -> impl Iterator<Item = Result<(GroupSpec, Counts), Report>> + 'a {
    let root = self.nodes[&key].root;
    specs.map(move |spec| {
      let mut counts = self.tree.empty_counts();
      for &(start, end) in &spec.ranges {
        self.tree.add(root, start, end, &mut counts)?;
        for state in listed(start, end) {
          if let Some(n) = counts.get_mut(self.states.index(state)) {
            *n = n.checked_sub(1).ok_or_else(|| {
              make_internal_report!("Explicit sites of state {state} exceed the reference counts of their group")
            })?;
          }
        }
      }
      Ok((spec, counts))
    })
  }
}

#[derive(Debug, Default)]
struct CountTree {
  rows: Vec<Row>,
}

#[derive(Debug, Clone)]
struct Row {
  start: usize,
  end: usize,
  children: Option<(usize, usize)>,
  counts: Counts,
}

impl CountTree {
  fn empty_counts(&self) -> Counts {
    smallvec![0; self.rows[0].counts.len()]
  }

  fn push(&mut self, row: Row) -> usize {
    let index = self.rows.len();
    self.rows.push(row);
    index
  }

  fn build(&mut self, states: &ProfilePath, start: usize, end: usize, cuts: &[usize]) -> usize {
    let mut counts = smallvec![0; states.n_states()];
    let children = if cuts.is_empty() {
      for &c in &states.root()[start..end] {
        if let Some(n) = counts.get_mut(states.index(c)) {
          *n += 1;
        }
      }
      None
    } else {
      let mid = cuts.len().div_euclid(2);
      let left = self.build(states, start, cuts[mid], &cuts[..mid]);
      let right = self.build(states, cuts[mid], end, &cuts[mid + 1..]);
      for (i, n) in counts.iter_mut().enumerate() {
        *n = self.rows[left].counts[i] + self.rows[right].counts[i];
      }
      Some((left, right))
    };
    self.push(Row {
      start,
      end,
      children,
      counts,
    })
  }

  fn edited(&mut self, states: &ProfilePath, parent: usize, changes: &[Change]) -> Result<usize, Report> {
    if changes.is_empty() {
      return Ok(parent);
    }
    let mut row = self.rows[parent].clone();
    if let Some((left, right)) = row.children {
      let mid = changes.partition_point(|change| change.0 < self.rows[left].end);
      let left = self.edited(states, left, &changes[..mid])?;
      let right = self.edited(states, right, &changes[mid..])?;
      row.children = Some((left, right));
      for (i, n) in row.counts.iter_mut().enumerate() {
        *n = self.rows[left].counts[i] + self.rows[right].counts[i];
      }
    } else {
      for &(pos, from, to) in changes {
        if let Some(n) = row.counts.get_mut(states.index(from)) {
          *n = n.checked_sub(1).ok_or_else(|| {
            make_internal_report!(
              "Reference change at site {pos} removes absent state {from} from interval {}..{}",
              row.start,
              row.end
            )
          })?;
        }
        if let Some(n) = row.counts.get_mut(states.index(to)) {
          *n += 1;
        }
      }
    }
    Ok(self.push(row))
  }

  /// An interval contributes its whole composition or none of it, so every query
  /// range must be a union of intervals between coverage boundaries. A range that
  /// splits one would otherwise return a silently wrong count.
  fn add(&self, root: usize, start: usize, end: usize, counts: &mut [usize]) -> Result<(), Report> {
    let row = &self.rows[root];
    if let Some((left, right)) = row.children
      && (start > row.start || row.end > end)
    {
      let mid = self.rows[left].end;
      if start < mid {
        self.add(left, start, end, counts)?;
      }
      if mid < end {
        self.add(right, start, end, counts)?;
      }
      return Ok(());
    }
    if start > row.start || row.end > end {
      return make_internal_error!(
        "The count range {start}..{end} splits the interval {}..{} between coverage boundaries",
        row.start,
        row.end
      );
    }
    for (n, &k) in counts.iter_mut().zip(&row.counts) {
      *n += k;
    }
    Ok(())
  }
}

#[cfg(test)]
mod tests {
  use super::CountTree;
  use crate::test_utils::{make_nonuniform_gtr, run_sparse_marginal_with_newick};
  use eyre::Report;
  use treetime_primitives::Seq;

  #[test]
  fn edited_rejects_an_absent_reference_state() -> Result<(), Report> {
    let (_, sparse) = run_sparse_marginal_with_newick("(A:0.1,B:0.1)R;", ">A\nAC\n>B\nAC\n", &make_nonuniform_gtr()?)?;
    let states = &sparse.counts.as_ref().unwrap().states;
    let mut tree = CountTree::default();
    let root = tree.build(states, 0, 2, &[1]);
    let ac = Seq::try_from_str("AC")?;
    // C exists in the parent interval, but not in its left child.
    let error = tree.edited(states, root, &[(0, ac[1], ac[0])]).unwrap_err();
    assert!(error.to_string().contains("absent state C"));
    Ok(())
  }
}
