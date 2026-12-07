use crate::gtr::infer_gtr::common::MutationCounts;
use ndarray::{Array2, array};

pub(crate) fn changing_counts() -> MutationCounts {
  MutationCounts {
    nij: array![
      [0.0, 1.0, 2.0, 1.0],
      [1.0, 0.0, 3.0, 2.0],
      [2.0, 3.0, 0.0, 1.0],
      [2.0, 3.0, 3.0, 0.0]
    ],
    Ti: array![12.0, 20.0, 14.0, 12.4],
    root_state: array![3.0, 2.0, 3.0, 4.0],
  }
}

pub(crate) fn changing_other_counts() -> MutationCounts {
  MutationCounts {
    nij: array![
      [0.0, 6.0, 1.0, 0.0],
      [4.0, 0.0, 1.0, 5.0],
      [1.0, 0.0, 0.0, 7.0],
      [0.0, 4.0, 6.0, 0.0]
    ],
    Ti: array![30.0, 8.0, 9.0, 21.0],
    root_state: array![6.0, 1.0, 1.0, 4.0],
  }
}

pub(crate) fn unchanging_counts() -> MutationCounts {
  MutationCounts {
    nij: Array2::zeros((4, 4)),
    Ti: array![10.0, 10.0, 10.0, 10.0],
    root_state: array![2.0, 2.0, 2.0, 2.0],
  }
}
