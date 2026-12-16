//! Borrow the resolved history. The Fitch reference and probability messages stay unchanged.
mod output;
use crate::alphabet::alphabet::Alphabet;
use crate::partition::fitch::partition::PartitionFitch;
use crate::partition::marginal::reconstruction::SparseReconstruction;
use crate::partition::marginal::sparse::reconstruct::map_seq;
use crate::partition::storage::sparse::{FitchSeqDistribution, SparseEdgeObs};
use crate::seq::indel::InDel;
use crate::seq::mutation::Sub;
use eyre::{Report, WrapErr};
pub(crate) use output::{stream_preorder, tip_observations};
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_graph::scope::Inheritance;
use treetime_primitives::{AsciiChar, Seq};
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

  pub(crate) fn path(
    self,
    schedule: &GraphSchedule<'_>,
    key: GraphNodeKey,
  ) -> Result<(GraphNodeKey, Vec<EdgeEdits<'a>>), Report> {
    let mut path = Vec::new();
    let mut current = key;
    while let Some((parent, edge)) = self
      .inheritance()
      .sole_parent(schedule, current)
      .wrap_err_with(|| format!("When reconstructing the sequence of node {key}"))?
    {
      path.push(self.edge(edge)?);
      current = parent;
    }
    path.reverse();
    Ok((current, path))
  }

  pub(crate) fn sequence(self, schedule: &GraphSchedule<'_>, key: GraphNodeKey, impute: bool) -> Result<Seq, Report> {
    let (root, path) = self.path(schedule, key)?;
    #[cfg(test)]
    if !path.is_empty() {
      DESCENDANT_SEQUENCES.set(DESCENDANT_SEQUENCES.get() + 1);
    }
    let mut seq = self.root(root);
    for edge in path {
      edge.apply(&mut seq);
    }
    if self.inheritance().children(schedule, key).next().is_none() {
      self.finish_leaf(root, key, &mut seq, impute);
    }
    Ok(seq)
  }

  fn finish_leaf(self, root: GraphNodeKey, key: GraphNodeKey, seq: &mut Seq, impute: bool) {
    if !impute {
      let obs = self.observations(key);
      obs.fitch.restore_observations(seq, obs.unknown, self.alphabet());
      return;
    }
    // A globally unobserved column can have a structural root gap and an
    // unknown tip. There is no parent residue to inherit in that case.
    if let Self::Marginal(part) = self {
      let alphabet = &part.partition.alphabet;
      for &(start, end) in &part.partition.obs_nodes[&key].unknown {
        for (offset, state) in seq[start..end].iter_mut().enumerate() {
          if alphabet.is_gap(*state) {
            *state = part.node_states[&root].map_state(start + offset, *state, alphabet);
          }
        }
      }
    }
  }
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

  pub(crate) fn apply(&self, sequence: &mut Seq) {
    self.apply_window(0, sequence.as_mut_slice());
  }

  /// Apply only the part of the edits intersecting a requested output range.
  pub(super) fn apply_window(&self, offset: usize, letters: &mut [AsciiChar]) {
    let end = offset + letters.len();
    let first = if offset == 0 {
      0
    } else {
      self.subs.partition_point(|s| s.pos() < offset)
    };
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
