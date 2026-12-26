use crate::alphabet::alphabet::Alphabet;
use crate::partition::marginal::shared::update::MarginalNodeState;
use crate::partition::storage::observation_ranges::ObservationRanges;
use crate::seq::find_char_ranges::find_letter_ranges;
use crate::seq::indel::InDel;
use ndarray::Array2;
use std::collections::BTreeSet;
use treetime_primitives::{LogLh, Seq};

#[derive(Clone, Debug)]
pub struct DenseNodeState {
  pub seq: DenseSeqInfo,
  pub profile: DenseSeqDistribution,
}

impl MarginalNodeState for DenseNodeState {
  fn log_lh(&self) -> LogLh {
    self.profile.log_lh
  }
}

#[derive(Clone, Debug)]
pub(crate) struct DenseLeafObs {
  sequence: Seq,
  ranges: ObservationRanges,
}

impl DenseLeafObs {
  pub(crate) fn new(seq: &Seq, alphabet: &Alphabet) -> Self {
    let gaps = find_letter_ranges(seq, alphabet.gap());
    let unknown = find_letter_ranges(seq, alphabet.unknown());
    Self {
      sequence: seq.to_owned(),
      ranges: ObservationRanges::new(unknown, gaps),
    }
  }

  pub(crate) fn sequence(&self) -> &Seq {
    &self.sequence
  }

  pub(crate) fn seq_info(&self) -> DenseSeqInfo {
    DenseSeqInfo {
      subtree_no_data: self.ranges.non_char.clone(),
      ranges: self.ranges.clone(),
      variable_indel: BTreeSet::new(),
      sequence: self.sequence.clone(),
    }
  }
}

#[derive(Clone, Default, Debug)]
pub struct DenseSeqInfo {
  // A resolved gap can still have observed descendants. Keep their coverage
  // separate from this node's sequence until the forward pass.
  pub(crate) subtree_no_data: Vec<(usize, usize)>,
  pub(crate) ranges: ObservationRanges,
  pub(crate) variable_indel: BTreeSet<(usize, usize)>,
  pub(crate) sequence: Seq,
}

#[derive(Clone, Default, Debug)]
pub struct DenseEdgeBackward {
  pub(crate) child_no_data: Vec<(usize, usize)>,
  pub(crate) msg_to_parent: DenseSeqDistribution,
  pub(crate) msg_from_child: DenseSeqDistribution,
}

#[derive(Clone, Default, Debug)]
pub struct DenseEdgeForward {
  pub(crate) msg_to_child: DenseSeqDistribution,
}

#[derive(Clone, Default, Debug)]
pub struct DenseEdgeEstimate {
  pub(crate) indels: Vec<InDel>,
}

#[derive(Clone, Default, Debug)]
pub struct DenseSeqDistribution {
  pub(crate) dis: Array2<f64>,

  pub(crate) log_lh: LogLh,
}

impl DenseSeqDistribution {
  pub fn new(dis: Array2<f64>, log_lh: LogLh) -> Self {
    Self { dis, log_lh }
  }
}
