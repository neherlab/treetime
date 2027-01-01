use crate::alphabet::alphabet::Alphabet;
use crate::build::error::TreeBuildError;
use crate::build::pipeline::rebase_queries;
use crate::build::query::Query;
use crate::cancel::Cancel;
use crate::error::input_error;
use crate::seq::alignment::{NodeSeqInput, common_length};
use eyre::Report;
use itertools::{Itertools, izip};
use rayon::iter::{IntoParallelRefIterator, ParallelIterator};
use std::borrow::Borrow;
use std::cmp::Reverse;
use std::collections::BTreeMap;
use std::iter;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::NodeMap;
use treetime_primitives::{AsciiChar, AsciiTable, Seq, StateSet};

const CHUNK_SIZE: usize = 100;

#[derive(Clone, Debug)]
pub struct Samples {
  pub(crate) names: Vec<String>,
  pub(crate) alphabet: Box<Alphabet>,
  pub(crate) reference: Seq,
  pub(crate) queries: Vec<Query>,
}

impl Samples {
  pub(crate) fn encode<S: Borrow<Seq> + Sync>(
    records: impl IntoIterator<Item = Result<(String, S), Report>>,
    alphabet: &Alphabet,
    cancel: &dyn Cancel,
  ) -> Result<Self, Report> {
    let mut records = records.into_iter();
    let mut chunk: Vec<(String, S)> = records.by_ref().take(CHUNK_SIZE).try_collect()?;
    let Some((first_name, first_seq)) = chunk.first() else {
      return Err(Report::new(TreeBuildError::TooFewSequences { count: 0 }));
    };
    common_length(chunk.iter().map(|(name, seq)| (name.as_str(), seq.borrow())))?;
    let first = (first_name.clone(), first_seq.borrow().clone());
    let mut counts = StateCounts::new(first.1.len(), alphabet);
    let mut samples = Self {
      names: vec![],
      alphabet: Box::new(alphabet.clone()),
      reference: counts.consensus(),
      queries: vec![],
    };
    let mut unobserved = (0..first.1.len()).collect_vec();
    while !chunk.is_empty() {
      samples.push(chunk, &mut counts, &mut unobserved);
      cancel.check()?;
      chunk = records.by_ref().take(CHUNK_SIZE).try_collect()?;
      check_length(&first, &chunk)?;
    }
    let consensus = counts.consensus();
    rebase_queries(&mut samples.queries, &samples.reference, &consensus);
    samples.reference = consensus;
    Ok(samples)
  }

  pub(crate) fn len(&self) -> usize {
    self.queries.len()
  }

  pub fn names(&self) -> &[String] {
    &self.names
  }

  pub fn length(&self) -> usize {
    self.reference.len()
  }

  pub(crate) fn sequence(&self, index: usize) -> Seq {
    let alphabet = &self.alphabet;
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

  /// True for every column where at least one sample has a non-missing, non-gap observation.
  pub(crate) fn observed_columns(&self) -> Vec<bool> {
    let n = self.queries.len();
    self.coverage(Query::missing).into_iter().map(|m| m < n).collect()
  }

  pub fn variable_columns(&self) -> Vec<bool> {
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
          shared.intersection(&self.alphabet.char_to_set(reference))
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

  pub(crate) fn leaf_samples(&self, graph: &Graph, nodes: &NodeMap<NodeSeqInput>) -> Result<NodeMap<usize>, Report> {
    let by_name: BTreeMap<&str, usize> = self
      .names
      .iter()
      .enumerate()
      .map(|(index, name)| (name.as_str(), index))
      .collect();
    graph
      .get_leaves()
      .map(|leaf| {
        let name = &nodes[leaf.key()].name;
        let sample = by_name.get(name.as_str()).ok_or_else(|| {
          input_error(format!(
            "The tree has the leaf '{name}', but the encoded alignment has no sample of that name"
          ))
        })?;
        Ok((leaf.key(), *sample))
      })
      .collect()
  }

  pub(crate) fn leaf_sequences(
    &self,
    graph: &Graph,
    nodes: NodeMap<NodeSeqInput>,
    columns: Option<&[usize]>,
  ) -> Result<NodeMap<NodeSeqInput>, Report> {
    let leaves = self.leaf_samples(graph, &nodes)?;
    Ok(
      nodes
        .into_iter()
        .map(|(key, NodeSeqInput { name, seq })| {
          let seq = leaves.get(key).map_or(seq, |&sample| {
            let seq = self.sequence(sample);
            Some(match columns {
              Some(columns) => columns.iter().map(|&column| seq[column]).collect(),
              None => seq,
            })
          });
          (key, NodeSeqInput { name, seq })
        })
        .collect(),
    )
  }

  fn push<S: Borrow<Seq> + Sync>(
    &mut self,
    chunk: Vec<(String, S)>,
    counts: &mut StateCounts,
    unobserved: &mut Vec<usize>,
  ) {
    for (_, seq) in &chunk {
      counts.add(seq.borrow());
    }
    unobserved.retain(|&pos| {
      let Some(state) = counts.majority(pos) else {
        return true;
      };
      self.reference[pos] = state;
      false
    });
    let queries: Vec<Query> = chunk
      .par_iter()
      .map(|(_, seq)| Query::from_seq(seq.borrow(), &self.reference, &self.alphabet))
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

struct StateCounts {
  canonical: Vec<AsciiChar>,
  index: AsciiTable<u8>,
  counts: Vec<u32>,
}

impl StateCounts {
  fn new(length: usize, alphabet: &Alphabet) -> Self {
    let canonical = alphabet.canonical().collect_vec();
    let index = AsciiTable::from_fn(|state| {
      canonical
        .iter()
        .position(|&c| c == state)
        .and_then(|idx| u8::try_from(idx).ok())
        .unwrap_or(u8::MAX)
    });
    Self {
      counts: vec![0; length * canonical.len()],
      canonical,
      index,
    }
  }

  fn add(&mut self, seq: &Seq) {
    let n_states = self.canonical.len();
    if n_states == 4 {
      let (sites, _) = self.counts.as_chunks_mut::<4>();
      for (site, &state) in izip!(sites, seq.as_slice()) {
        let idx = usize::from(self.index[state]);
        if idx < 4 {
          site[idx] = site[idx].saturating_add(1);
        }
      }
      return;
    }
    for (site, &state) in izip!(self.counts.chunks_exact_mut(n_states), seq.as_slice()) {
      let idx = usize::from(self.index[state]);
      if idx < n_states {
        site[idx] = site[idx].saturating_add(1);
      }
    }
  }

  fn majority(&self, pos: usize) -> Option<AsciiChar> {
    let n_states = self.canonical.len();
    self.site_majority(&self.counts[pos * n_states..(pos + 1) * n_states])
  }

  fn consensus(&self) -> Seq {
    self
      .counts
      .chunks(self.canonical.len())
      .map(|site| self.site_majority(site).unwrap_or(self.canonical[0]))
      .collect()
  }

  fn site_majority(&self, site: &[u32]) -> Option<AsciiChar> {
    site
      .iter()
      .enumerate()
      .filter(|&(_, &count)| count > 0)
      .min_by_key(|&(index, &count)| (Reverse(count), index))
      .map(|(index, _)| self.canonical[index])
  }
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
