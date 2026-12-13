#[cfg(test)]
mod tests {
  use crate::o;
  use helpers::Silent;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use treetime_phylo_sys::{BuildErrorKind, Callbacks, Library, LogLevel, Request, build};

  #[rustfmt::skip]
  #[rstest]
  #[case::raxml8_zero_moves_to_first((Library::Raxml8, 0), 1)]
  #[case::raxml8_augur_seed_unchanged((Library::Raxml8, 235_813), 235_813)]
  #[case::raxml8_last_unchanged((Library::Raxml8, (1 << 63) - 1), (1 << 63) - 1)]
  #[case::raxml8_above_last_wraps((Library::Raxml8, 1 << 63), 2)]
  #[case::raxml8_far_above_last_wraps((Library::Raxml8, (1 << 63) + 5), 7)]
  #[case::raxml_ng_last_unchanged((Library::RaxmlNg, (1 << 31) - 1), (1 << 31) - 1)]
  #[case::raxml_ng_above_last_wraps((Library::RaxmlNg, 1 << 31), 0)]
  #[case::raxml_ng_far_above_last_wraps((Library::RaxmlNg, (1 << 31) + 6), 6)]
  #[case::cmaple_full_range_unchanged((Library::Cmaple, u64::MAX), u64::MAX)]
  #[case::veryfasttree_unused_unchanged((Library::Veryfasttree, u64::MAX), u64::MAX)]
  #[trace]
  fn test_library_seed(#[case] (library, seed): (Library, u64), #[case] expected: u64) {
    assert_eq!(expected, library.library_seed(seed));
  }

  #[rstest]
  #[case::cmaple(Library::Cmaple)]
  #[case::iqtree(Library::Iqtree)]
  #[case::fasttree(Library::Fasttree)]
  #[case::raxml_ng(Library::RaxmlNg)]
  #[case::raxml8(Library::Raxml8)]
  #[case::veryfasttree(Library::Veryfasttree)]
  #[trace]
  fn test_library_without_archive_reports_unavailable(#[case] library: Library) {
    let request = Request {
      names: vec![o!("sample")],
      sequences: vec![],
      model: o!(""),
      options: vec![],
      seed: 1,
      threads: 1,
    };
    let expected = if library.is_available() {
      BuildErrorKind::InvalidInput
    } else {
      BuildErrorKind::Unavailable
    };
    let actual = build(library, request, &Silent).unwrap_err().kind;
    assert_eq!(expected, actual);
  }

  mod helpers {
    use super::{Callbacks, LogLevel};

    pub(super) struct Silent;

    impl Callbacks for Silent {
      fn log(&self, _: LogLevel, _: &str) {}

      fn progress(&self, _: f64) {}

      fn is_cancelled(&self) -> bool {
        false
      }
    }
  }
}
