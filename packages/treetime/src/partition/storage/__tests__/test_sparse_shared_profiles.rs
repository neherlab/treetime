#[cfg(test)]
mod tests {
  use crate::partition::storage::sparse::{RangedTables, SharedProfiles, SharedTable};
  use itertools::Itertools;
  use pretty_assertions::assert_eq;
  use proptest::prelude::*;
  use smallvec::smallvec;
  use std::collections::BTreeMap;

  #[test]
  fn test_sparse_fixed_profiles_iterate_in_state_order_and_replace_on_insert() {
    let mut fixed = SharedProfiles::default();
    fixed.insert(helpers::char(b'G'), smallvec![0.0, 0.0, 1.0, 0.0]);
    fixed.insert(helpers::char(b'A'), smallvec![1.0, 0.0, 0.0, 0.0]);
    fixed.insert(helpers::char(b'T'), smallvec![0.0, 0.0, 0.0, 1.0]);
    fixed.insert(helpers::char(b'A'), smallvec![0.5, 0.5, 0.0, 0.0]);

    let expected = vec![
      (helpers::char(b'A'), vec![0.5, 0.5, 0.0, 0.0]),
      (helpers::char(b'G'), vec![0.0, 0.0, 1.0, 0.0]),
      (helpers::char(b'T'), vec![0.0, 0.0, 0.0, 1.0]),
    ];
    assert_eq!(expected, helpers::entries(&fixed));
  }

  #[test]
  fn test_sparse_interned_tables_merge_identical_rows_and_keep_the_rest() {
    let profiles = |rows: [(u8, [f64; 4]); 2]| {
      let mut profiles = SharedProfiles::default();
      for (state, row) in rows {
        profiles.insert(helpers::char(state), smallvec![row[0], row[1], row[2], row[3]]);
      }
      profiles
    };
    let a = [0.7, 0.1, 0.1, 0.1];
    let c = [0.1, 0.7, 0.1, 0.1];
    let other = [0.6, 0.2, 0.1, 0.1];
    let tables: RangedTables = [
      SharedTable {
        ranges: vec![(0, 2), (10, 12)].into(),
        profiles: profiles([(b'A', a), (b'C', c)]),
      },
      SharedTable {
        ranges: vec![(5, 6)].into(),
        profiles: profiles([(b'A', other), (b'C', c)]),
      },
      SharedTable {
        ranges: vec![(2, 4), (20, 21)].into(),
        profiles: profiles([(b'A', a), (b'C', c)]),
      },
    ]
    .into_iter()
    .collect();

    let interned = tables.interned();

    let summary = interned
      .profiles()
      .iter()
      .enumerate()
      .map(|(id, profiles)| (interned.ranges_of(id), helpers::entries(profiles)))
      .collect_vec();
    assert_eq!(
      summary,
      vec![
        (
          vec![(0, 4), (10, 12), (20, 21)],
          vec![(helpers::char(b'A'), a.to_vec()), (helpers::char(b'C'), c.to_vec())]
        ),
        (
          vec![(5, 6)],
          vec![(helpers::char(b'A'), other.to_vec()), (helpers::char(b'C'), c.to_vec())]
        ),
      ]
    );
    assert_eq!(interned.index_at(3), Some(0));
    assert_eq!(interned.index_at(5), Some(1));
    assert_eq!(interned.index_at(7), None);
  }

  proptest! {
    #[test]
    fn test_prop_sparse_fixed_profiles_matches_btreemap(inserts in generators::inserts()) {
      let mut fixed = SharedProfiles::default();
      let mut model = BTreeMap::new();
      for (state, dis) in inserts {
        fixed.insert(state, dis.iter().copied().collect());
        model.insert(state, dis);
      }

      let expected_lookups = generators::STATES.iter().map(|&c| model.get(&helpers::char(c)).cloned()).collect_vec();
      let actual_lookups = generators::STATES
        .iter()
        .map(|&c| fixed.get(helpers::char(c)).map(|entry| entry.dis.to_vec()))
        .collect_vec();
      prop_assert_eq!(expected_lookups, actual_lookups);

      let expected = model.into_iter().collect_vec();
      prop_assert_eq!(expected, helpers::entries(&fixed));
    }
  }

  mod generators {
    use proptest::collection::vec;
    use proptest::prelude::*;
    use treetime_primitives::AsciiChar;

    pub(super) const STATES: &[u8] = b"-ACGNRTY";

    pub(super) fn inserts() -> impl Strategy<Value = Vec<(AsciiChar, Vec<f64>)>> {
      let insert = (
        prop::sample::select(STATES.to_vec()).prop_map(AsciiChar::from_byte_unchecked),
        vec(0.0..1.0_f64, 4),
      );
      vec(insert, 0..20)
    }
  }

  mod helpers {
    use crate::partition::storage::sparse::SharedProfiles;
    use treetime_primitives::AsciiChar;

    pub(super) fn entries(fixed: &SharedProfiles) -> Vec<(AsciiChar, Vec<f64>)> {
      fixed
        .iter()
        .map(|entry| (entry.state, entry.dis.to_vec()))
        .collect()
    }

    pub(super) fn char(c: u8) -> AsciiChar {
      AsciiChar::from_byte_unchecked(c)
    }
  }
}
