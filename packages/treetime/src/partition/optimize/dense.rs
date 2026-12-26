use crate::gtr::gtr::GTR;
use crate::partition::storage::dense::{DenseEdgeBackward, DenseEdgeForward, DenseSeqDistribution};
use ndarray::{Array1, Array2, ArrayView1, s};
use std::iter::once;

pub(crate) fn get_coefficients(
  msg_to_parent: &DenseSeqDistribution,
  msg_to_child: &DenseSeqDistribution,
  gtr: &GTR,
) -> PartitionContribution {
  let coefficients = msg_to_parent.dis.dot(gtr.v()) * msg_to_child.dis.dot(&gtr.v_inv().t());
  PartitionContribution::new(coefficients, gtr)
}

pub struct PartitionContribution {
  pub(crate) coefficients: Array2<f64>,
  pub(crate) excluded: Vec<(usize, usize)>,
  pub(crate) rate_eigvals: Array1<f64>,
  pub(crate) certified_decay_rate: Option<f64>,
}

impl PartitionContribution {
  pub(super) fn from_edge(gtr: &GTR, backward: &DenseEdgeBackward, forward: &DenseEdgeForward) -> Self {
    let rows = backward.msg_to_parent.dis.nrows();
    if backward.excluded.as_slice() == [(0, rows)] {
      return Self::new(Array2::zeros((0, gtr.v().ncols())), gtr);
    }
    let mut contribution = get_coefficients(&backward.msg_to_parent, &forward.msg_to_child, gtr);
    contribution.excluded.clone_from(&backward.excluded);
    contribution
  }

  pub(crate) fn new(coefficients: Array2<f64>, gtr: &GTR) -> Self {
    Self {
      coefficients,
      excluded: Vec::new(),
      rate_eigvals: gtr.rate_eigvals(),
      certified_decay_rate: gtr.certified_decay_rate(),
    }
  }

  /// Iterate the contiguous blocks between sorted, disjoint exclusions.
  /// The matrix stays in alignment order for every evaluation of the edge.
  /// The edge objective takes the blocks, so that its inner loop walks the
  /// rows of one block directly rather than branching once per site.
  pub(crate) fn blocks(&self) -> impl Iterator<Item = impl Iterator<Item = (f64, ArrayView1<'_, f64>)>> {
    let starts = once(0).chain(self.excluded.iter().map(|&(_, end)| end));
    let ends = self
      .excluded
      .iter()
      .map(|&(start, _)| start)
      .chain(once(self.coefficients.nrows()));
    starts.zip(ends).map(|(start, end)| {
      self
        .coefficients
        .slice(s![start..end, ..])
        .into_outer_iter()
        .map(|row| (1.0, row))
    })
  }

  pub(crate) fn sites(&self) -> impl Iterator<Item = (f64, ArrayView1<'_, f64>)> {
    let starts = once(0).chain(self.excluded.iter().map(|&(_, end)| end));
    let ends = self
      .excluded
      .iter()
      .map(|&(start, _)| start)
      .chain(once(self.coefficients.nrows()));
    starts
      .zip(ends)
      .flat_map(|(start, end)| self.coefficients.slice(s![start..end, ..]).into_outer_iter())
      .map(|row| (1.0, row))
  }
}
