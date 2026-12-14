use crate::alphabet::alphabet::Alphabet;
use crate::build::error::TreeBuildError;
use crate::build::query::{Query, observed_states};
use crate::cancel::Cancel;
use crate::make_error;
use crate::seq::alignment::{NodeSeqInput, common_length};
use eyre::Report;
use itertools::{Itertools, izip};
use rayon::iter::{IntoParallelRefIterator, ParallelIterator};
use std::borrow::Borrow;
use std::cmp::Reverse;
use std::collections::BTreeMap;
use std::iter;
use treetime_graph::key_map::NodeMap;
use treetime_primitives::{Seq, StateSet};

pub(crate) const SEED_POOL: usize = 100;

pub(crate) const N_SEEDS: usize = 3;

#[derive(Clone, Debug)]
pub struct Samples {
  pub(crate) names: Vec<String>,
  pub(crate) reference: Seq,
  pub(crate) queries: Vec<Query>,
  pub(crate) seeds: Vec<usize>,
}

impl Samples {
  pub fn encode<S: Borrow<Seq> + Sync>(
    records: impl IntoIterator<Item = Result<(String, S), Report>>,
    alphabet: &Alphabet,
    cancel: &dyn Cancel,
  ) -> Result<Self, Report> {
    let mut records = records.into_iter();
    let pool: Vec<(String, S)> = records.by_ref().take(SEED_POOL).try_collect()?;
    let Some((first_name, first_seq)) = pool.first() else {
      return make_error!("Cannot build a tree without sequences");
    };
    let first = (first_name.clone(), first_seq.borrow().clone());
    check_length(&first, &pool)?;
    let seeds = choose_seeds(&pool, alphabet);
    let seed_seqs = seeds.iter().map(|&index| pool[index].1.borrow()).collect_vec();
    let reference = consensus(seed_seqs.iter().copied(), alphabet)?;
    let mut unobserved = (0..reference.len())
      .filter(|&pos| !seed_seqs.iter().any(|seq| alphabet.is_canonical(seq[pos])))
      .collect_vec();
    let mut samples = Self {
      names: vec![],
      reference,
      queries: vec![],
      seeds,
    };
    samples.push(pool, &mut unobserved, alphabet);
    loop {
      cancel.check()?;
      let chunk: Vec<(String, S)> = records.by_ref().take(SEED_POOL).try_collect()?;
      if chunk.is_empty() {
        break;
      }
      check_length(&first, &chunk)?;
      samples.push(chunk, &mut unobserved, alphabet);
    }
    Ok(samples)
  }

  pub fn len(&self) -> usize {
    self.queries.len()
  }

  pub fn is_empty(&self) -> bool {
    self.queries.is_empty()
  }

  pub fn names(&self) -> &[String] {
    &self.names
  }

  pub fn length(&self) -> usize {
    self.reference.len()
  }

  pub(crate) fn sequence(&self, index: usize, alphabet: &Alphabet) -> Seq {
    let query = &self.queries[index];
    let mut seq = self.reference.clone();
    for &(start, end) in query.missing() {
      seq[start..end].fill(alphabet.unknown());
    }
    for &(start, end) in query.gaps() {
      seq[start..end].fill(alphabet.gap());
    }
    for &(pos, states) in query.entries() {
      seq[pos] = alphabet.set_to_char(states);
    }
    seq
  }

  pub fn mask(&self) -> Vec<bool> {
    let missing = self.coverage(Query::missing);
    let gaps = self.coverage(Query::gaps);
    izip!(missing, gaps)
      .map(|(missing, gaps)| missing - gaps == self.queries.len())
      .collect()
  }

  pub fn variable_columns(&self, alphabet: &Alphabet) -> Vec<bool> {
    let mut shared: Vec<Option<StateSet>> = vec![None; self.length()];
    let mut differing = vec![0_usize; self.length()];
    for &(pos, states) in self.queries.iter().flat_map(Query::entries) {
      differing[pos] += 1;
      shared[pos] = Some(shared[pos].map_or(states, |shared| shared.intersection(&states)));
    }
    izip!(self.coverage(Query::missing), differing, shared, self.reference.iter())
      .map(|(missing, differing, shared, &reference)| {
        let Some(shared) = shared else {
          return false;
        };
        let shared = if missing + differing < self.queries.len() {
          shared.intersection(&alphabet.char_to_set(reference))
        } else {
          shared
        };
        shared.is_empty()
      })
      .collect()
  }

  fn coverage(&self, ranges: impl Fn(&Query) -> &[(usize, usize)]) -> Vec<usize> {
    let mut steps = vec![0_isize; self.length() + 1];
    for &(start, end) in self.queries.iter().flat_map(ranges) {
      steps[start] += 1;
      steps[end] -= 1;
    }
    steps
      .iter()
      .take(self.length())
      .scan(0_isize, |depth, step| {
        *depth += step;
        Some(depth.unsigned_abs())
      })
      .collect()
  }

  pub(crate) fn fill_leaf_sequences(&self, nodes: &mut NodeMap<NodeSeqInput>, alphabet: &Alphabet) {
    let index: BTreeMap<&str, usize> = self
      .names
      .iter()
      .enumerate()
      .map(|(index, name)| (name.as_str(), index))
      .collect();
    for node in nodes.values_mut().filter(|node| node.seq.is_none()) {
      if let Some(&index) = index.get(node.name.as_str()) {
        node.seq = Some(self.sequence(index, alphabet));
      }
    }
  }

  fn push<S: Borrow<Seq> + Sync>(&mut self, chunk: Vec<(String, S)>, unobserved: &mut Vec<usize>, alphabet: &Alphabet) {
    let canonical = alphabet.canonical().collect_vec();
    unobserved.retain(|&pos| {
      let mut counts = vec![0_usize; canonical.len()];
      for (_, seq) in &chunk {
        if let Some(states) = observed_states(seq.borrow()[pos], alphabet) {
          for (count, &state) in izip!(&mut counts, &canonical) {
            *count += usize::from(states.contains(state));
          }
        }
      }
      let Some((index, _)) = counts
        .iter()
        .enumerate()
        .filter(|&(_, &count)| count > 0)
        .min_by_key(|&(index, &count)| (Reverse(count), index))
      else {
        return true;
      };
      self.reference[pos] = canonical[index];
      false
    });
    let queries: Vec<Query> = chunk
      .par_iter()
      .map(|(_, seq)| Query::from_seq(seq.borrow(), &self.reference, alphabet))
      .collect();
    self.queries.extend(queries);
    self.names.extend(chunk.into_iter().map(|(name, _)| name));
  }
}

fn check_length<S: Borrow<Seq>>(first: &(String, Seq), chunk: &[(String, S)]) -> Result<(), Report> {
  common_length(
    iter::once((first.0.as_str(), &first.1)).chain(chunk.iter().map(|(name, seq)| (name.as_str(), seq.borrow()))),
  )?;
  Ok(())
}

fn choose_seeds<S: Borrow<Seq> + Sync>(pool: &[(String, S)], alphabet: &Alphabet) -> Vec<usize> {
  let missing: Vec<usize> = pool
    .par_iter()
    .map(|(_, seq)| Query::count_missing(seq.borrow(), alphabet))
    .collect();
  (0..pool.len())
    .sorted_by_key(|&index| (missing[index], index))
    .take(N_SEEDS)
    .sorted()
    .collect()
}

pub(crate) fn consensus<'a>(seqs: impl IntoIterator<Item = &'a Seq>, alphabet: &Alphabet) -> Result<Seq, Report> {
  let canonical = alphabet.canonical().collect_vec();
  let mut counts: Vec<usize> = vec![];
  let mut length = None;
  for seq in seqs {
    let length = *length.get_or_insert_with(|| {
      counts = vec![0; seq.len() * canonical.len()];
      seq.len()
    });
    if seq.len() != length {
      return make_error!(
        "All sequences must have the same length, found {} and {length}",
        seq.len()
      );
    }
    for (pos, state) in seq.iter().enumerate() {
      if let Some(index) = canonical.iter().position(|c| c == state) {
        counts[pos * canonical.len() + index] += 1;
      }
    }
  }
  if length.is_none() {
    return make_error!("Cannot compute the consensus of no sequences");
  }
  Ok(
    counts
      .chunks(canonical.len())
      .map(|site| {
        let index = site
          .iter()
          .enumerate()
          .min_by_key(|&(index, &count)| (Reverse(count), index))
          .map_or(0, |(index, _)| index);
        canonical[index]
      })
      .collect(),
  )
}

pub(crate) fn check_names(names: &[String]) -> Result<(), TreeBuildError> {
  let unnamed = names
    .iter()
    .positions(String::is_empty)
    .map(|index| index + 1)
    .collect_vec();
  if !unnamed.is_empty() {
    return Err(TreeBuildError::EmptyNames { numbers: unnamed });
  }
  let duplicates = names.iter().duplicates().cloned().collect_vec();
  if !duplicates.is_empty() {
    return Err(TreeBuildError::DuplicateNames { names: duplicates });
  }
  Ok(())
}
