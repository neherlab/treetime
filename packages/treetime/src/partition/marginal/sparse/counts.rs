//! Count covered Fitch residues independently of branch lengths. Missing-run
//! endpoints partition the root into intervals shared by all partial groups.
//! Substitutions and indel sequences update only the affected paths in a
//! persistent segment tree. Unknown ranges mask inherited counts.
use super::layout::GroupSpec;
use super::partition::PartitionMarginalSparse;
use super::path_states::PathStates;
use crate::alphabet::alphabet::Alphabet;
use crate::cancel::Cancel;
use crate::partition::storage::sparse::INLINE_STATES;
use crate::partition::storage::sparse::SparseEdgeObs;
use crate::seq::indel::InDel;
use crate::seq::mutation::Sub;
use eyre::{Report, WrapErr};
use smallvec::{SmallVec, smallvec};
use std::sync::Arc;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::key_map::EdgeMap;
use treetime_graph::key_map::NodeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_primitives::{AsciiChar, AsciiTable, Seq};
use treetime_utils::interval::range_difference::range_difference;
use treetime_utils::{make_internal_error, make_internal_report};

pub(super) type Counts = SmallVec<[usize; INLINE_STATES]>;

#[derive(Debug)]
pub(in crate::partition::marginal) struct FitchCounts {
  // Exact cache key. The partition can be edited in place between updates.
  root_sequence: Seq,
  obs_edges: EdgeMap<SparseEdgeObs>,
  tree: CountTree,
  nodes: NodeMap<NodeCounts>,
}

#[derive(Debug)]
struct NodeCounts {
  parent: Option<(GraphNodeKey, GraphEdgeKey)>,
  root: usize,
  missing: Vec<(usize, usize)>,
  gaps: Vec<(usize, usize)>,
  observed: Counts,
}

impl FitchCounts {
  pub(super) fn prepare(
    partition: &PartitionMarginalSparse,
    schedule: &GraphSchedule<'_>,
    states: &PathStates<'_>,
    previous: Option<Arc<Self>>,
    cancel: &dyn Cancel,
  ) -> Result<Arc<Self>, Report> {
    if partition.length != partition.root_sequence.len() {
      return make_internal_error!(
        "Partition length {} differs from Fitch root length {}",
        partition.length,
        partition.root_sequence.len()
      );
    }
    let inheritance = &partition.inheritance;
    let parent_of = |key| {
      inheritance
        .parent(schedule, key)
        .map(|(_, parent, edge)| (parent, edge))
    };
    let index = StateIndex::new(&partition.alphabet);
    let observations = &partition.obs_nodes;
    if let Some(old) = previous
      && old.tree.index == index
      && old.root_sequence == partition.root_sequence
      && old.obs_edges == partition.obs_edges
      && old.nodes.len() == observations.len()
      && observations.iter().all(|(key, obs)| {
        old.nodes.get(key).is_some_and(|node| {
          node.parent == parent_of(key) && node.missing == obs.ranges.non_char && node.gaps == obs.ranges.gaps
        })
      })
    {
      return Ok(old);
    }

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
    let mut tree = CountTree {
      index,
      rows: Vec::new(),
    };
    let base = tree.build(&partition.root_sequence, 0, partition.length, &cuts);
    let mut nodes = NodeMap::<NodeCounts>::new();
    for &key in schedule.preorder() {
      let Some(obs) = partition.obs_nodes.get(key) else {
        continue;
      };
      let ranges = &obs.ranges.non_char;
      cancel.check()?;
      let parent = parent_of(key);
      let root = match parent {
        Some((above, edge)) => {
          let source = &nodes[&above];
          let indels = checked_indels(
            &partition.obs_edges[&edge].indels,
            &source.gaps,
            &obs.ranges.gaps,
            partition.length,
          )
          .wrap_err_with(|| format!("Invalid indels on edge {edge} ({above} to {key})"))?;
          tree
            .edited(source.root, states.subs(edge), &indels)
            .wrap_err_with(|| format!("Invalid Fitch history on edge {edge} ({above} to {key})"))?
        },
        None => base,
      };
      let mut absent = tree.empty_counts();
      for &(start, end) in ranges {
        tree.add(root, start, end, &mut absent)?;
      }
      let mut observed = Counts::with_capacity(tree.index.n_states);
      for ((c, &total), excluded) in partition.alphabet.canonical().zip(&tree.rows[root].counts).zip(absent) {
        let n = total
          .checked_sub(excluded)
          .ok_or_else(|| make_internal_report!("Excluded sites exceed counts of {c} at node {key}"))?;
        observed.push(n);
      }
      nodes.insert(
        key,
        NodeCounts {
          parent,
          root,
          missing: ranges.clone(),
          gaps: obs.ranges.gaps.clone(),
          observed,
        },
      );
    }
    Ok(Arc::new(Self {
      root_sequence: partition.root_sequence.clone(),
      obs_edges: partition.obs_edges.clone(),
      tree,
      nodes,
    }))
  }

  pub(super) fn missing(&self, key: GraphNodeKey) -> &[(usize, usize)] {
    &self.nodes[&key].missing
  }

  /// Only canonical slots are populated. This excludes gaps, unknowns and ambiguity codes.
  pub(super) fn observed(&self, key: GraphNodeKey) -> &Counts {
    &self.nodes[&key].observed
  }

  pub(super) fn add_unlisted(
    &self,
    key: GraphNodeKey,
    start: usize,
    end: usize,
    listed: impl Iterator<Item = AsciiChar>,
    counts: &mut Counts,
  ) -> Result<(), Report> {
    self.tree.add(self.nodes[&key].root, start, end, counts)?;
    self.remove_listed(listed, counts)
  }

  fn remove_listed(&self, listed: impl Iterator<Item = AsciiChar>, counts: &mut Counts) -> Result<(), Report> {
    for state in listed {
      if let Some(n) = counts.get_mut(self.tree.index.slot(state)) {
        *n = n.checked_sub(1).ok_or_else(|| {
          make_internal_report!("Explicit sites of state {state} exceed the reference counts of their group")
        })?;
      }
    }
    Ok(())
  }

  /// A detached message may introduce new boundaries inside cached intervals.
  /// Read just the cut fragments from the same node's Fitch path.
  #[cfg(test)]
  pub(super) fn placement_groups<'a>(
    &'a self,
    key: GraphNodeKey,
    sequence: &'a dyn super::path_states::NodeSeq,
    specs: impl Iterator<Item = GroupSpec> + 'a,
    sites: &'a super::candidate_sites::CandidateSites,
  ) -> impl Iterator<Item = Result<(GroupSpec, Counts), Report>> + 'a {
    specs.map(move |spec| {
      let mut counts = self.tree.empty_counts();
      for &(start, end) in spec.ranges.iter() {
        self
          .tree
          .add_with_fragment(self.nodes[&key].root, start, end, &mut counts, &|row, counts| {
            let fragment = (start.max(row.start), end.min(row.end));
            sequence.for_each_state(&[fragment], &mut |_, state| {
              if let Some(n) = counts.get_mut(self.tree.index.slot(state)) {
                *n += 1;
              }
            });
            Ok(())
          })?;
        self.remove_listed(sites.in_range(start, end), &mut counts)?;
      }
      Ok((spec, counts))
    })
  }

  /// Folding may change the groups and the list of explicit positions.
  /// Subtract these positions using the current message's reference labels.
  pub(super) fn groups<'a, I: Iterator<Item = AsciiChar> + 'a>(
    &'a self,
    key: GraphNodeKey,
    specs: impl Iterator<Item = GroupSpec> + 'a,
    listed: impl Fn(usize, usize) -> I + 'a,
  ) -> impl Iterator<Item = Result<(GroupSpec, Counts), Report>> + 'a {
    specs.map(move |spec| {
      let mut counts = self.tree.empty_counts();
      for &(start, end) in spec.ranges.iter() {
        self.add_unlisted(key, start, end, listed(start, end), &mut counts)?;
      }
      Ok((spec, counts))
    })
  }
}

#[derive(Debug)]
struct CountTree {
  index: StateIndex,
  rows: Vec<Row>,
}

#[derive(Debug, Clone)]
struct Row {
  start: usize,
  end: usize,
  children: Option<(usize, usize)>,
  counts: Counts,
}

// Edges can list deletions before insertions. Both endpoints must be
// ordered for the two partition points used when a run crosses a split.
fn checked_indels<'a>(
  events: &'a [InDel],
  parent: &[(usize, usize)],
  child: &[(usize, usize)],
  length: usize,
) -> Result<SmallVec<[&'a InDel; 4]>, Report> {
  if events.is_empty() && parent == child {
    return Ok(SmallVec::new());
  }
  let mut runs: SmallVec<[_; 4]> = events.iter().collect();
  runs.sort_unstable_by_key(|event| event.range);
  for run in &runs {
    let (start, end) = run.range;
    if start >= end || end > length || end - start != run.seq.len() {
      return make_internal_error!("Invalid indel range {start}..{end} for {} letters", run.seq.len());
    }
  }
  if runs.array_windows().any(|[a, b]| a.range.1 > b.range.0) {
    return make_internal_error!("Overlapping indels in a Fitch edge");
  }
  // A reroot can leave an inherited residue masked as unknown above a
  // deletion. Only resolved gaps determine the direction of an indel.
  // Adjacent events may be separate after composing alignment partitions.
  for (deletion, from, to) in [(true, child, parent), (false, parent, child)] {
    let mut events = runs.iter().filter(|run| run.is_deletion() == deletion);
    for (mut start, end) in range_difference(from, to) {
      while start < end {
        let Some(run) = events.next() else {
          return make_internal_error!("Missing Fitch indel for gap transition at {start}..{end}");
        };
        if run.range.0 != start || run.range.1 > end {
          return make_internal_error!(
            "Fitch {:?} at {:?} conflicts with gap transition at {start}..{end}",
            run.kind,
            run.range
          );
        }
        start = run.range.1;
      }
    }
    if let Some(run) = events.next() {
      return make_internal_error!("Fitch {:?} at {:?} has no matching gap transition", run.kind, run.range);
    }
  }
  Ok(runs)
}

impl CountTree {
  fn empty_counts(&self) -> Counts {
    smallvec![0; self.index.n_states]
  }

  fn push(&mut self, row: Row) -> usize {
    let index = self.rows.len();
    self.rows.push(row);
    index
  }

  fn build(&mut self, sequence: &Seq, start: usize, end: usize, cuts: &[usize]) -> usize {
    let mut counts = self.empty_counts();
    let children = if cuts.is_empty() {
      for &c in &sequence[start..end] {
        if let Some(n) = counts.get_mut(self.index.slot(c)) {
          *n += 1;
        }
      }
      None
    } else {
      let mid = cuts.len().div_euclid(2);
      let left = self.build(sequence, start, cuts[mid], &cuts[..mid]);
      let right = self.build(sequence, cuts[mid], end, &cuts[mid + 1..]);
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

  fn edited(&mut self, parent: usize, subs: &[Sub], indels: &[&InDel]) -> Result<usize, Report> {
    if subs.is_empty() && indels.is_empty() {
      return Ok(parent);
    }
    let mut row = self.rows[parent].clone();
    if let Some((left, right)) = row.children {
      let boundary = self.rows[left].end;
      let mid = subs.partition_point(|sub| sub.pos() < boundary);
      // A run crossing the split contributes a different slice to each side.
      let left_end = indels.partition_point(|event| event.range.0 < boundary);
      let right_start = indels.partition_point(|event| event.range.1 <= boundary);
      let left = self.edited(left, &subs[..mid], &indels[..left_end])?;
      let right = self.edited(right, &subs[mid..], &indels[right_start..])?;
      row.children = Some((left, right));
      for (i, n) in row.counts.iter_mut().enumerate() {
        *n = self.rows[left].counts[i] + self.rows[right].counts[i];
      }
    } else {
      // Each leaf has uniform endpoint coverage. Apply only the slice of
      // each run inside it, including for adjacent runs in a single leaf.
      for event in indels {
        let (start, end) = event.range;
        let lo = start.max(row.start);
        let hi = end.min(row.end);
        for &c in &event.seq[lo - start..hi - start] {
          if let Some(n) = row.counts.get_mut(self.index.slot(c)) {
            if event.is_deletion() {
              *n = n
                .checked_sub(1)
                .ok_or_else(|| make_internal_report!("Deletion at {lo}..{hi} removes absent state {c}"))?;
            } else {
              *n += 1;
            }
          }
        }
      }
      for sub in subs {
        let (pos, from, to) = (sub.pos(), sub.reff(), sub.qry());
        if let Some(n) = row.counts.get_mut(self.index.slot(from)) {
          *n = n.checked_sub(1).ok_or_else(|| {
            make_internal_report!(
              "Reference change at site {pos} removes absent state {from} from interval {}..{}",
              row.start,
              row.end
            )
          })?;
        }
        if let Some(n) = row.counts.get_mut(self.index.slot(to)) {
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
    self.add_with_fragment(root, start, end, counts, &|row, _| {
      make_internal_error!(
        "The count range {start}..{end} splits the interval {}..{} between coverage boundaries",
        row.start,
        row.end
      )
    })
  }

  fn add_with_fragment(
    &self,
    root: usize,
    start: usize,
    end: usize,
    counts: &mut [usize],
    fragment: &impl Fn(&Row, &mut [usize]) -> Result<(), Report>,
  ) -> Result<(), Report> {
    let row = &self.rows[root];
    if let Some((left, right)) = row.children
      && (start > row.start || row.end > end)
    {
      let mid = self.rows[left].end;
      if start < mid {
        self.add_with_fragment(left, start, end, counts, fragment)?;
      }
      if mid < end {
        self.add_with_fragment(right, start, end, counts, fragment)?;
      }
      return Ok(());
    }
    if start > row.start || row.end > end {
      return fragment(row, counts);
    }
    for (n, &k) in counts.iter_mut().zip(&row.counts) {
      *n += k;
    }
    Ok(())
  }
}

#[derive(Debug, PartialEq)]
struct StateIndex {
  n_states: usize,
  index: AsciiTable<u8>,
}

impl StateIndex {
  fn slot(&self, c: AsciiChar) -> usize {
    usize::from(self.index[c])
  }
  fn new(alphabet: &Alphabet) -> Self {
    let canonical: SmallVec<[AsciiChar; INLINE_STATES]> = alphabet.canonical().collect();
    let n_states = canonical.len();
    let index = AsciiTable::from_fn(|c| {
      canonical
        .iter()
        .position(|&state| state == c)
        .and_then(|index| u8::try_from(index).ok())
        .unwrap_or(u8::MAX)
    });
    Self { n_states, index }
  }
}

#[cfg(test)]
mod tests {
  use super::{CountTree, StateIndex};
  use crate::seq::mutation::Sub;
  use crate::test_utils::{make_nonuniform_gtr, run_sparse_marginal_with_newick};
  use eyre::Report;
  use treetime_primitives::Seq;

  #[test]
  fn indels_must_match_resolved_gaps() -> Result<(), Report> {
    use crate::test_utils::{deletion, insertion};
    let a = Seq::try_from_str("A")?;
    let del = deletion((0, 1), a.clone());
    let ins = insertion((0, 1), a);
    let gap = &[(0, 1)][..];
    let none = &[][..];
    let deletions = &[del][..];
    let insertions = &[ins][..];
    for (events, parent, child) in [
      (deletions, none, none),
      (insertions, none, none),
      (deletions, gap, none),
      (insertions, none, gap),
      (&[], gap, none),
      (deletions, none, &[(0, 2)]),
    ] {
      let error = super::checked_indels(events, parent, child, 2).unwrap_err();
      assert!(error.to_string().contains("gap transition"));
    }
    Ok(())
  }

  #[test]
  fn mixed_indels_cross_coverage_boundaries() -> Result<(), Report> {
    use crate::test_utils::{deletion, insertion};
    let mut tree = CountTree {
      index: StateIndex::new(&crate::alphabet::alphabet::Alphabet::default()),
      rows: Vec::new(),
    };
    let root = tree.build(&Seq::try_from_str("--GTAC")?, 0, 6, &[1, 2, 4, 5]);
    let events = [
      deletion((4, 6), Seq::try_from_str("AC")?),
      insertion((0, 2), Seq::try_from_str("CA")?),
    ];
    let child = tree.edited(root, &[], &super::checked_indels(&events, &[(0, 2)], &[(4, 6)], 6)?)?;
    let expected = tree.build(&Seq::try_from_str("CAGT--")?, 0, 6, &[1, 2, 4, 5]);
    let error = tree.add(child, 2, 3, &mut tree.empty_counts()).unwrap_err();
    assert!(error.to_string().contains("splits the interval"));
    for (start, end) in [(0, 1), (1, 2), (2, 4), (4, 5), (5, 6)] {
      let mut actual = tree.empty_counts();
      let mut reference = tree.empty_counts();
      tree.add(child, start, end, &mut actual)?;
      tree.add(expected, start, end, &mut reference)?;
      assert_eq!(actual, reference);
    }
    Ok(())
  }

  #[test]
  fn edited_rejects_an_absent_reference_state() -> Result<(), Report> {
    let (_, sparse) = run_sparse_marginal_with_newick("(A:0.1,B:0.1)R;", ">A\nAC\n>B\nAC\n", &make_nonuniform_gtr()?)?;

    let mut tree = CountTree {
      index: StateIndex::new(&sparse.partition.alphabet),
      rows: Vec::new(),
    };
    let root = tree.build(&sparse.partition.root_sequence, 0, 2, &[1]);
    let ac = Seq::try_from_str("AC")?;
    // C exists in the parent interval, but not in its left child.
    let error = tree.edited(root, &[Sub::new(ac[1], 0_usize, ac[0])?], &[]).unwrap_err();
    assert!(error.to_string().contains("absent state C"));
    Ok(())
  }
}
