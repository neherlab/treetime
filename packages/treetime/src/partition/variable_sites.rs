use crate::alphabet::alphabet::Alphabet;
use itertools::Itertools;
use treetime_primitives::{Seq, StateSet};

pub fn variable_site_count(columns: &[usize], tips: &[&Seq], alphabet: &Alphabet) -> usize {
  columns
    .iter()
    .filter(|&&column| is_variable_column(column, tips, alphabet))
    .count()
}

pub fn variable_site_columns(length: usize, tips: &[&Seq], alphabet: &Alphabet) -> Vec<usize> {
  (0..length)
    .filter(|&column| is_variable_column(column, tips, alphabet))
    .collect()
}

fn is_variable_column(column: usize, tips: &[&Seq], alphabet: &Alphabet) -> bool {
  let states = tips
    .iter()
    .map(|tip| tip[column])
    .filter(|&state| !alphabet.is_gap(state) && state != alphabet.unknown())
    .map(|state| alphabet.char_to_set(state))
    .collect_vec();
  !states.is_empty() && StateSet::from_intersection(&states).is_empty()
}
