use itertools::Itertools;
use std::collections::BTreeSet;
use std::fmt;
use treetime_primitives::{AsciiChar, Seq};
use treetime_utils::interval::range::range_contains;
use treetime_utils::interval::range_difference::range_difference;
use treetime_utils::interval::range_intersection::{range_intersection, range_intersection_iter};
use treetime_utils::interval::range_union::range_union_iter;

pub(crate) fn sort_indels(indels: &mut [InDel]) {
  indels.sort_by_key(|i| i.range);
}

pub(crate) fn state_indels(states: impl Iterator<Item = (usize, AsciiChar, AsciiChar)>, gap: AsciiChar) -> Vec<InDel> {
  let mut indels: Vec<InDel> = Vec::new();
  for (pos, parent, child) in states {
    let (kind, state) = match (parent == gap, child == gap) {
      (false, true) => (InDelKind::Deletion, parent),
      (true, false) => (InDelKind::Insertion, child),
      _ => continue,
    };
    match indels.last_mut() {
      Some(last) if last.kind == kind && last.range.1 == pos => {
        last.range.1 = pos + 1;
        last.seq.push(state);
      },
      _ => indels.push(InDel {
        range: (pos, pos + 1),
        seq: Seq::from_iter([state]),
        kind,
        split_from: None,
      }),
    }
  }
  indels
}

pub(crate) fn compute_node_ranges(
  child_non_chars: &[&Vec<(usize, usize)>],
  child_gaps: &[&Vec<(usize, usize)>],
) -> NodeRanges {
  let non_char = range_intersection_iter(child_non_chars.iter().copied()).collect_vec();
  let gap_union = range_union_iter(child_gaps.iter().copied()).collect_vec();
  let consensus_gaps = range_intersection(&[non_char.clone(), gap_union]);
  let unknown = range_difference(&non_char, &consensus_gaps);
  NodeRanges { non_char, unknown }
}

pub(crate) struct NodeRanges {
  pub(crate) non_char: Vec<(usize, usize)>,
  pub(crate) unknown: Vec<(usize, usize)>,
}

pub(crate) fn resolve_indels_backward(
  child_gaps: &[&Vec<(usize, usize)>],
  child_unknown: &[&Vec<(usize, usize)>],
  child_variable_indels: &[&BTreeSet<(usize, usize)>],
  length: usize,
) -> IndelsBackward {
  // Each class has disjoint runs within a child. Toggle at both ends,
  // including touching runs, and classify only after all ties have passed.
  const GAP: u8 = 4;
  const VARIABLE: u8 = 2;
  const UNKNOWN: u8 = 1;

  let n_children = child_gaps.len();

  if n_children == 1 {
    return IndelsBackward {
      variable_indel: child_variable_indels[0].clone(),
      resolved_gaps: child_gaps[0].clone(),
    };
  }

  let mut events = Vec::new();
  for i in 0..n_children {
    let mut add = |&(lo, hi): &(usize, usize), class| {
      events.push((lo, i, class));
      events.push((hi, i, class));
    };
    for range in child_gaps[i] {
      add(range, GAP);
    }
    for range in child_variable_indels[i] {
      add(range, VARIABLE);
    }
    for range in child_unknown[i] {
      add(range, UNKNOWN);
    }
  }
  events.sort_unstable_by_key(|event| event.0);
  let mut active = vec![0_u8; n_children];
  // Highest active bit wins, in gap, variable, unknown order.
  let class = |mask: u8| {
    if mask & GAP != 0 {
      3
    } else if mask & VARIABLE != 0 {
      2
    } else {
      usize::from(mask)
    }
  };
  let mut counts = [n_children, 0, 0, 0];
  let mut variable_indel = BTreeSet::new();
  let mut resolved_gaps: Vec<(usize, usize)> = Vec::new();
  for &[(lo, child, flag), (hi, _, _)] in events.array_windows() {
    let mask = &mut active[child];
    counts[class(*mask)] -= 1;
    *mask ^= flag;
    counts[class(*mask)] += 1;
    if lo == hi {
      continue;
    }
    debug_assert!(hi <= length);
    let [_, n_unknown, n_variable, n_gapped] = counts;
    if (n_gapped == 0 && (n_variable + n_unknown < n_children)) || n_unknown == n_children {
      continue;
    }

    let n_no_seq = n_gapped + n_unknown;
    if n_gapped > 0 && (n_no_seq + n_variable == n_children) {
      if let Some(last) = resolved_gaps.last_mut() {
        if last.1 == lo {
          last.1 = hi;
        } else {
          resolved_gaps.push((lo, hi));
        }
      } else {
        resolved_gaps.push((lo, hi));
      }
    } else {
      variable_indel.insert((lo, hi));
    }
  }

  IndelsBackward {
    variable_indel,
    resolved_gaps,
  }
}

pub(crate) struct IndelsBackward {
  pub(crate) variable_indel: BTreeSet<(usize, usize)>,
  pub(crate) resolved_gaps: Vec<(usize, usize)>,
}

pub(crate) fn resolve_indels_forward(
  variable_indel: &BTreeSet<(usize, usize)>,
  node_gaps: &[(usize, usize)],
  node_non_char: &[(usize, usize)],
  parent_gaps: &[(usize, usize)],
  parent_sequence: &Seq,
  node_sequence: &Seq,
) -> (Vec<InDel>, Vec<(usize, usize)>) {
  let breakpoints = collect_breakpoints(
    parent_gaps
      .iter()
      .copied()
      .chain(node_gaps.iter().copied())
      .chain(node_non_char.iter().copied())
      .chain(variable_indel.iter().copied()),
  );

  let mut new_node_gaps: Vec<(usize, usize)> = Vec::new();
  let mut deletions: Vec<InDel> = Vec::new();
  let mut insertions: Vec<InDel> = Vec::new();

  for (lo, hi) in breakpoints.iter().copied().tuple_windows() {
    let in_parent = range_contains(parent_gaps, lo);
    let in_node = range_contains(node_gaps, lo);
    let in_non_char = range_contains(node_non_char, lo);
    let in_vi = variable_indel_at(variable_indel, lo);

    if in_node && !in_parent {
      if let Some(last) = deletions.last_mut().filter(|d| d.range.1 == lo) {
        last.range.1 = hi;
        last.seq.extend(parent_sequence[lo..hi].iter().copied());
      } else {
        deletions.push(InDel {
          range: (lo, hi),
          seq: (&parent_sequence[lo..hi]).into(),
          kind: InDelKind::Deletion,
          split_from: None,
        });
      }
      if let Some(last) = new_node_gaps.last_mut().filter(|l| l.1 == lo) {
        last.1 = hi;
      } else {
        new_node_gaps.push((lo, hi));
      }
    } else if in_parent && !in_node && !in_non_char && !in_vi {
      if let Some(last) = insertions.last_mut().filter(|i| i.range.1 == lo) {
        last.range.1 = hi;
        last.seq.extend(node_sequence[lo..hi].iter().copied());
      } else {
        insertions.push(InDel {
          range: (lo, hi),
          seq: (&node_sequence[lo..hi]).into(),
          kind: InDelKind::Insertion,
          split_from: None,
        });
      }
    } else if in_parent {
      if let Some(last) = new_node_gaps.last_mut().filter(|l| l.1 == lo) {
        last.1 = hi;
      } else {
        new_node_gaps.push((lo, hi));
      }
    }
  }

  (deletions.into_iter().chain(insertions).collect(), new_node_gaps)
}

#[derive(Clone, Debug, Ord, PartialOrd, Eq, PartialEq)]
pub struct InDel {
  pub(crate) range: (usize, usize),
  pub(crate) seq: Seq,
  pub(crate) kind: InDelKind,
  pub(crate) split_from: Option<SplitFrom>,
}

impl InDel {
  pub(crate) fn invert(&mut self) {
    self.kind = match self.kind {
      InDelKind::Insertion => InDelKind::Deletion,
      InDelKind::Deletion => InDelKind::Insertion,
    };
  }

  pub(crate) fn is_deletion(&self) -> bool {
    self.kind == InDelKind::Deletion
  }
}

#[cfg_attr(
  dylint_lib = "custom",
  expect(
    handwritten_fmt_impl,
    reason = "an indel renders in range notation with the replaced characters"
  )
)]
impl fmt::Display for InDel {
  fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
    let delta_str = if self.is_deletion() {
      format!("{} -> {}", self.seq.as_str(), "-".repeat(self.seq.len()))
    } else {
      format!("{} -> {}", "-".repeat(self.seq.len()), self.seq.as_str())
    };
    write!(f, "{}--{}: {}", self.range.0, self.range.1, delta_str)
  }
}

#[derive(Clone, Copy, Debug, Ord, PartialOrd, Eq, PartialEq)]
pub struct SplitFrom {
  pub(crate) index: usize,
  pub(crate) range: (usize, usize),
}

#[derive(Clone, Copy, Debug, Ord, PartialOrd, Eq, PartialEq)]
pub enum InDelKind {
  Insertion,
  Deletion,
}

fn collect_breakpoints(ranges: impl Iterator<Item = (usize, usize)>) -> Vec<usize> {
  let mut bp: Vec<usize> = ranges.flat_map(|(lo, hi)| <[usize; 2]>::from((lo, hi))).collect();
  bp.sort_unstable();
  bp.dedup();
  bp
}

fn variable_indel_at(ranges: &BTreeSet<(usize, usize)>, pos: usize) -> bool {
  ranges
    .range(..=(pos, usize::MAX))
    .next_back()
    .is_some_and(|&(_, end)| pos < end)
}
