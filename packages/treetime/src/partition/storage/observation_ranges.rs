use treetime_utils::interval::range_union::range_union_iter;

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct ObservationRanges {
  pub(crate) unknown: Vec<(usize, usize)>,
  pub(crate) gaps: Vec<(usize, usize)>,
  pub(crate) non_char: Vec<(usize, usize)>,
}

impl ObservationRanges {
  pub(crate) fn new(unknown: Vec<(usize, usize)>, gaps: Vec<(usize, usize)>) -> Self {
    let non_char = range_union_iter([&unknown, &gaps].into_iter()).collect();
    Self {
      unknown,
      gaps,
      non_char,
    }
  }

  pub(crate) fn set_gaps(&mut self, gaps: Vec<(usize, usize)>) {
    if self.gaps != gaps {
      *self = Self::new(std::mem::take(&mut self.unknown), gaps);
    }
  }

  /// Changing the unknown mask inside an inherited gap leaves coverage unchanged.
  pub(crate) fn set_unknown(&mut self, unknown: Vec<(usize, usize)>) -> bool {
    if self.unknown == unknown {
      return false;
    }
    let updated = Self::new(unknown, std::mem::take(&mut self.gaps));
    let changed = self.non_char != updated.non_char;
    *self = updated;
    changed
  }
}
