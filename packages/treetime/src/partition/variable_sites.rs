use crate::alphabet::alphabet::Alphabet;
use itertools::{Itertools, izip};
use treetime_primitives::{Seq, StateSet};

pub fn variable_site_count(columns: &[usize], tips: &[&Seq], alphabet: &Alphabet) -> usize {
  shared_states(columns, tips, alphabet)
    .into_iter()
    .filter(|shared| is_variable(*shared))
    .count()
}

pub fn variable_site_columns(length: usize, tips: &[&Seq], alphabet: &Alphabet) -> Vec<usize> {
  let columns = (0..length).collect_vec();
  izip!(&columns, shared_states(&columns, tips, alphabet))
    .filter(|(_, shared)| is_variable(*shared))
    .map(|(&column, _)| column)
    .collect()
}

fn shared_states(columns: &[usize], tips: &[&Seq], alphabet: &Alphabet) -> Vec<Option<StateSet>> {
  let mut shared: Vec<Option<StateSet>> = vec![None; columns.len()];
  for tip in tips {
    for (shared, &column) in izip!(&mut shared, columns) {
      let state = tip[column];
      if alphabet.is_gap(state) || alphabet.is_unknown(state) {
        continue;
      }
      let states = alphabet.char_to_set(state);
      *shared = Some(shared.map_or(states, |shared| shared.intersection(&states)));
    }
  }
  shared
}

fn is_variable(shared: Option<StateSet>) -> bool {
  shared.is_some_and(|shared| shared.is_empty())
}
