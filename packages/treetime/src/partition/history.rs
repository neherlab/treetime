mod output;
use crate::alphabet::alphabet::Alphabet;
use crate::partition::fitch::partition::PartitionFitch;
use crate::partition::marginal::reconstruction::SparseReconstruction;
use crate::partition::marginal::sparse::reconstruct::map_seq;
use crate::partition::storage::sparse::{FitchSeqDistribution, SparseEdgeObs};
use crate::seq::indel::InDel;
use crate::seq::mutation::Sub;
use crate::seq::overlay::SeqOverlay;
use eyre::{Report, WrapErr};
use itertools::izip;
pub(crate) use output::stream_preorder;
use std::borrow::Cow;
use std::collections::BTreeMap;
use std::sync::Arc;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::key_map::NodeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_graph::scope::Inheritance;
use treetime_primitives::{AsciiChar, Seq};
use treetime_utils::interval::range_difference::range_difference;
use treetime_utils::interval::range_intersection::range_intersection;
use treetime_utils::interval::range_union::range_union;
use treetime_utils::make_internal_report;

#[cfg(test)]
thread_local! {
  pub(crate) static DESCENDANT_SEQUENCES: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

#[derive(Clone, Copy)]
pub(crate) enum History<'a> {
  Fitch(&'a PartitionFitch),
  Marginal(&'a SparseReconstruction),
}

impl<'a> History<'a> {
  fn alphabet(self) -> &'a Alphabet {
    match self {
      Self::Fitch(part) => &part.alphabet,
      Self::Marginal(part) => &part.partition.alphabet,
    }
  }

  fn observations(self, key: GraphNodeKey) -> Observations<'a> {
    match self {
      Self::Fitch(part) => {
        let obs = &part.nodes[&key].seq;
        Observations {
          fitch: &obs.fitch,
          unknown: &obs.unknown,
          gaps: &obs.gaps,
        }
      },
      Self::Marginal(part) => {
        let obs = &part.partition.obs_nodes[&key];
        Observations {
          fitch: &obs.fitch,
          unknown: &obs.unknown,
          gaps: &obs.gaps,
        }
      },
    }
  }

  pub(crate) fn inheritance(self) -> &'a Inheritance {
    match self {
      Self::Fitch(part) => &part.inheritance,
      Self::Marginal(part) => &part.partition.inheritance,
    }
  }

  pub(crate) fn root(self, key: GraphNodeKey) -> Seq {
    match self {
      Self::Fitch(part) => part.nodes[&key].seq.sequence.clone(),
      Self::Marginal(part) => map_seq(
        &part.node_states[&key],
        &part.partition.root_sequence,
        &part.partition.alphabet,
      ),
    }
  }

  pub(crate) fn edge(self, key: GraphEdgeKey) -> Result<EdgeEdits<'a>, Report> {
    match self {
      Self::Fitch(part) => Ok(EdgeEdits::fitch(&part.edges[&key], &part.alphabet)),
      Self::Marginal(part) => {
        let subs = part
          .edges
          .estimates
          .get(key)
          .ok_or_else(|| make_internal_report!("No resolved estimate for edge {key}"))?;
        Ok(EdgeEdits {
          subs,
          indels: part.resolved_indels(key),
          alphabet: &part.partition.alphabet,
        })
      },
    }
  }

  fn path(self, schedule: &GraphSchedule<'_>, key: GraphNodeKey) -> Result<EditPath<'a>, Report> {
    EditPath::new(self.inheritance(), schedule, key, |_, edge| self.edge(edge))
  }

  pub(crate) fn sequence(self, schedule: &GraphSchedule<'_>, key: GraphNodeKey, impute: bool) -> Result<Seq, Report> {
    let path = self.path(schedule, key)?;
    let root = path.root;
    #[cfg(test)]
    if key != root {
      DESCENDANT_SEQUENCES.set(DESCENDANT_SEQUENCES.get() + 1);
    }
    let mut seq = path.replay(self.root(root));
    if self.inheritance().children(schedule, key).next().is_none() {
      self.finish_leaf(root, key, &mut seq, impute);
    }
    Ok(seq)
  }

  pub(crate) fn internal_overlays(self, schedule: &GraphSchedule<'_>) -> Result<NodeMap<SeqOverlay>, Report> {
    let inheritance = self.inheritance();
    let mut roots = NodeMap::new();
    let mut nodes = NodeMap::<(GraphNodeKey, BTreeMap<usize, AsciiChar>)>::new();
    for &key in schedule.preorder() {
      if inheritance.children(schedule, key).next().is_none() {
        continue;
      }
      let node = if let Some((_, parent, edge)) = inheritance.parent(schedule, key) {
        let (root, mut overrides) = nodes[&parent].clone();
        self.edge(edge)?.apply_overrides(&mut overrides);
        (root, overrides)
      } else {
        roots.insert(key, Arc::new(self.root(key)));
        (key, BTreeMap::new())
      };
      nodes.insert(key, node);
    }
    Ok(
      nodes
        .into_iter()
        .map(|(key, (root, overrides))| (key, SeqOverlay::new(Arc::clone(&roots[&root]), overrides)))
        .collect(),
    )
  }

  fn finish_leaf(self, root: GraphNodeKey, key: GraphNodeKey, seq: &mut Seq, impute: bool) {
    if !impute {
      let obs = self.observations(key);
      obs.fitch.restore_observations(seq, obs.unknown, self.alphabet());
      return;
    }
    if let Self::Marginal(part) = self {
      let alphabet = &part.partition.alphabet;
      let unobserved = range_intersection(&[
        part.partition.obs_nodes[&key].unknown.clone(),
        part.partition.obs_nodes[&root].unknown.clone(),
      ]);
      for (start, end) in unobserved {
        for (offset, state) in seq[start..end].iter_mut().enumerate() {
          *state = part.node_states[&root].map_state(start + offset, *state, alphabet);
        }
      }
    }
  }
}

pub(crate) struct EditPath<'a> {
  root: GraphNodeKey,
  edits: Vec<EdgeEdits<'a>>,
}

impl<'a> EditPath<'a> {
  pub(crate) fn new(
    inheritance: &Inheritance,
    schedule: &GraphSchedule<'_>,
    key: GraphNodeKey,
    edge: impl Fn(GraphNodeKey, GraphEdgeKey) -> Result<EdgeEdits<'a>, Report>,
  ) -> Result<Self, Report> {
    let mut edits = Vec::new();
    let mut current = key;
    while let Some((parent, id)) = inheritance
      .sole_parent(schedule, current)
      .wrap_err_with(|| format!("When reconstructing the sequence of node {key}"))?
    {
      let edit = edge(current, id)?;
      if !edit.subs.is_empty() || !edit.indels.is_empty() {
        edits.push(edit);
      }
      current = parent;
    }
    edits.reverse();
    Ok(Self { root: current, edits })
  }

  pub(crate) fn replay(&self, mut sequence: Seq) -> Seq {
    for edit in &self.edits {
      edit.apply(&mut sequence);
    }
    sequence
  }

  pub(crate) fn replay_through_deletions(&self, mut sequence: Seq) -> DeletedStates {
    let mut deleted = vec![];
    for edit in &self.edits {
      for sub in edit.subs {
        sequence[sub.pos()] = sub.qry();
      }
      for indel in edit.indels {
        let (start, end) = indel.range;
        if indel.is_deletion() {
          deleted = range_union(&[deleted, vec![indel.range]]);
        } else {
          sequence[start..end].copy_from_slice(&indel.seq);
          deleted = range_difference(&deleted, &[indel.range]);
        }
      }
    }
    DeletedStates {
      states: sequence,
      deleted,
    }
  }

  fn window<'s>(&self, root: &'s Seq, start: usize, end: usize) -> Cow<'s, [AsciiChar]> {
    let mut letters = Cow::Borrowed(&root[start..end]);
    for edit in &self.edits {
      let first = edit.subs.partition_point(|s| s.pos() < start);
      if edit.subs.get(first).is_some_and(|s| s.pos() < end)
        || edit.indels.iter().any(|i| i.range.0 < end && i.range.1 > start)
      {
        edit.apply_window(start, letters.to_mut(), first);
      }
    }
    letters
  }
}

pub(crate) struct DeletedStates {
  pub(crate) states: Seq,
  pub(crate) deleted: Vec<(usize, usize)>,
}

struct Observations<'a> {
  fitch: &'a FitchSeqDistribution,
  unknown: &'a [(usize, usize)],
  gaps: &'a [(usize, usize)],
}

pub(crate) struct EdgeEdits<'a> {
  pub(crate) subs: &'a [Sub],
  pub(crate) indels: &'a [InDel],
  alphabet: &'a Alphabet,
}

impl<'a> EdgeEdits<'a> {
  pub(crate) fn fitch(edge: &'a SparseEdgeObs, alphabet: &'a Alphabet) -> Self {
    Self {
      subs: edge.fitch_subs(),
      indels: &edge.indels,
      alphabet,
    }
  }

  fn apply_overrides(&self, overrides: &mut BTreeMap<usize, AsciiChar>) {
    for sub in self.subs {
      overrides.insert(sub.pos(), sub.qry());
    }
    for indel in self.indels {
      let (start, end) = indel.range;
      if indel.is_deletion() {
        overrides.extend((start..end).map(|pos| (pos, self.alphabet.gap())));
      } else {
        overrides.extend(izip!(start..end, indel.seq.iter().copied()));
      }
    }
  }

  pub(crate) fn apply(&self, sequence: &mut Seq) {
    self.apply_window(0, sequence.as_mut_slice(), 0);
  }

  fn apply_window(&self, offset: usize, letters: &mut [AsciiChar], first: usize) {
    let end = offset + letters.len();
    for sub in &self.subs[first..] {
      if sub.pos() >= end {
        break;
      }
      letters[sub.pos() - offset] = sub.qry();
    }
    for indel in self.indels {
      let (start, stop) = indel.range;
      let lo = start.max(offset);
      let hi = stop.min(end);
      if lo >= hi {
        continue;
      }
      let dest = &mut letters[lo - offset..hi - offset];
      if indel.is_deletion() {
        dest.fill(self.alphabet.gap());
      } else {
        dest.copy_from_slice(&indel.seq[lo - start..hi - start]);
      }
    }
  }
}

#[cfg(test)]
mod tests {
  use super::{EdgeEdits, EditPath};
  use crate::seq::indel::{InDel, InDelKind};
  use crate::seq::mutation::Sub;
  use crate::test_utils::{NUC_ALPHABET, find_node_key_by_name};
  use eyre::Report;
  use std::borrow::Cow;
  use std::slice::from_ref;
  use treetime_graph::schedule::GraphSchedule;
  use treetime_graph::scope::Inheritance;
  use treetime_io::nwk::nwk_read;
  use treetime_primitives::Seq;

  #[test]
  fn test_edit_path_clips_indels_and_borrows_untouched_ranges() -> Result<(), Report> {
    let parsed = nwk_read(b"((A:1,B:1)inner:1,C:1)root;".as_slice())?;
    let graph = parsed.graph;
    let schedule = GraphSchedule::new(&graph)?;
    let leaf = find_node_key_by_name(&graph, &parsed.names, "A").unwrap();
    let root = Seq::try_from_str("AA---GGTTA")?;
    let payload = Seq::try_from_str("CGT")?;
    let insert = InDel {
      range: (2, 5),
      seq: payload.clone(),
      kind: InDelKind::Insertion,
      split_from: None,
    };
    let delete = InDel {
      range: (6, 9),
      seq: Seq::try_from_str("GTT")?,
      kind: InDelKind::Deletion,
      split_from: None,
    };
    let sub = Sub::new(payload[1], 3_usize, payload[0])?;
    let path = EditPath::new(&Inheritance::ALL, &schedule, leaf, |child, _| {
      Ok(if child != leaf {
        EdgeEdits {
          subs: &[],
          indels: from_ref(&insert),
          alphabet: &NUC_ALPHABET,
        }
      } else {
        EdgeEdits {
          subs: from_ref(&sub),
          indels: from_ref(&delete),
          alphabet: &NUC_ALPHABET,
        }
      })
    })?;
    let expected = Seq::try_from_str("AACCTG---A")?;
    assert_eq!(expected, path.replay(root.clone()));
    for start in 0..root.len() {
      for end in start + 1..=root.len() {
        let letters = path.window(&root, start, end);
        assert_eq!(&expected[start..end], letters.as_ref());
        if end <= 2 || (start >= 5 && end <= 6) || start >= 9 {
          assert!(matches!(letters, Cow::Borrowed(_)));
        }
      }
    }
    Ok(())
  }
}
