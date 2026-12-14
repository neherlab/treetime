use crate::alphabet::alphabet::Alphabet;
use crate::build::error::TreeBuildError;
use crate::build::query::{Query, observed_states};
use crate::cancel::Cancel;
use crate::make_error;
use crate::seq::alignment::common_length;
use eyre::Report;
use itertools::{Itertools, izip};
use rayon::iter::{IntoParallelRefIterator, ParallelIterator};
use std::borrow::Borrow;
use std::cmp::Reverse;
use std::iter;
use treetime_primitives::Seq;

/// Number of records read before the build picks its seeds and its reference, and the number encoded at once after
pub(crate) const SEED_POOL: usize = 100;

/// Number of samples the build places first, whose Fitch root is the reference
pub(crate) const N_SEEDS: usize = 3;

/// The samples of a tree build, each encoded against one reference as it is read, so that the build keeps no
/// sequence beyond the reference and the records of the seed pool
#[derive(Clone, Debug)]
pub struct Samples {
  pub(crate) names: Vec<String>,
  pub(crate) reference: Seq,
  pub(crate) queries: Vec<Query>,
  pub(crate) seeds: Vec<usize>,
}

impl Samples {
  /// Encode the records of an alignment as they arrive. The seeds are the most complete of the first records, and
  /// the reference is their Fitch root: at each site the state most of them share, the first canonical state in a
  /// tie. Where no seed has a canonical state, the first chunk of records that observes the site sets it to the state
  /// most of them allow. Every query encoded before is missing at that site, so the change leaves them as they are.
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

  /// Encode `chunk`, after setting the reference at the sites of `unobserved` that the chunk observes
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

/// Fail unless the records of `chunk` have the length of the first record
fn check_length<S: Borrow<Seq>>(first: &(String, Seq), chunk: &[(String, S)]) -> Result<(), Report> {
  common_length(
    iter::once((first.0.as_str(), &first.1)).chain(chunk.iter().map(|(name, seq)| (name.as_str(), seq.borrow()))),
  )?;
  Ok(())
}

/// The `N_SEEDS` records of `pool` with the fewest missing sites, the earlier record in a tie, in input order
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

/// The most common canonical state of each site of `seqs`, the first canonical state in a tie or where no sequence
/// has a canonical state. The sequences must have one length.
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

/// Fail unless every name is present and distinct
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
