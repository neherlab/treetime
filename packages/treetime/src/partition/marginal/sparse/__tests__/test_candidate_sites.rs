#[cfg(test)]
mod tests {
  use crate::partition::marginal::sparse::candidate_sites::{Candidate, CandidateSites};
  use proptest::prelude::*;
  use std::collections::BTreeMap;
  use treetime_primitives::AsciiChar;

  #[test]
  fn substitutions_override_explicit_rows_and_preserve_other_references() {
    let [a, c, g, t] = (*b"ACGT").map(AsciiChar::from_byte_unchecked);
    let events = [
      Candidate::explicit(1, g, 0),
      Candidate::explicit(1, c, 1),
      Candidate::substitution(5, a, 0, c),
      Candidate::explicit(5, t, 1),
      Candidate::substitution(8, g, 1, t),
    ];
    let mut sites = CandidateSites::from_sorted(2, events.into_iter());
    sites.fill_missing_references(|_, pos, state| if pos == 5 { g } else { state });
    let rows: Vec<_> = sites
      .iter()
      .map(|(pos, state, refs)| (pos, state, refs.to_vec()))
      .collect();
    assert_eq!(
      rows,
      vec![
        (1, g, vec![Some(g), Some(g)]),
        (5, a, vec![Some(c), Some(g)]),
        (8, g, vec![Some(g), Some(t)])
      ]
    );
  }

  proptest! {
    #[test]
    fn candidates_match_position_map(
      inputs in prop::collection::vec(prop::collection::vec((0..12_usize,0..4_usize,prop::option::of(0..4_usize)),0..25),1..10)
    ) {
      let letters=(*b"ACGT").map(AsciiChar::from_byte_unchecked);
      let mut expected=BTreeMap::new();
      let mut streams=Vec::new();
      for (i,events) in inputs.iter().enumerate() {
        let mut subs=Vec::new();
        let mut rows=Vec::new();
        for &(pos,x,reference) in events {
          let state=letters[x];
          let entry=expected.entry(pos).or_insert_with(||(state,vec![None;inputs.len()]));
          if let Some(y)=reference {
            entry.0=state;
            entry.1[i]=Some(letters[y]);
            subs.push(Candidate::substitution(pos,state,i,letters[y]));
          } else {
            rows.push(Candidate::explicit(pos,state,i));
          }
        }
        subs.sort_by_key(|c|c.pos);
        rows.sort_by_key(|c|c.pos);
        streams.push((subs,rows));
      }
      let actual=CandidateSites::from_children(streams.iter().map(|(subs,rows)|(subs.iter().copied(),rows.iter().copied())));
      let actual: Vec<_>=actual.iter().map(|(pos,state,refs)|(pos,(state,refs.to_vec()))).collect();
      prop_assert_eq!(actual,expected.into_iter().collect::<Vec<_>>());
    }
  }
}
