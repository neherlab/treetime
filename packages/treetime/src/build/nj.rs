use crate::build::monitor::Phase;
use crate::build::query::Query;
use crate::cancel::Cancel;
use crate::gtr::jc_distance::jukes_cantor_distance;
use crate::make_internal_report;
use eyre::Report;
use itertools::{Itertools, izip};
use rayon::iter::{IntoParallelIterator, IntoParallelRefIterator, ParallelExtend, ParallelIterator};
use std::collections::BTreeMap;
use treetime_graph::graph::Graph;
use treetime_graph::node::GraphNodeKey;
use treetime_primitives::Seq;
use treetime_utils::cast::ToF64Exact;

const DISTANCE_BLOCKS: usize = 100;

pub(crate) fn jc_distances(
  queries: &[Query],
  reference: &Seq,
  n_states: usize,
  phase: &Phase<'_>,
) -> Result<Vec<f64>, Report> {
  let n = queries.len();
  let length = reference.len();
  let block = n.div_ceil(DISTANCE_BLOCKS).max(1);
  let mut distances = Vec::with_capacity(n * n);
  for first_row in (0..n).step_by(block) {
    phase.step(first_row, n)?;
    let end_row = (first_row + block).min(n);
    distances.par_extend((first_row * n..end_row * n).into_par_iter().map(|index| {
      let (i, j) = (index.div_euclid(n), index.rem_euclid(n));
      if i == j {
        return 0.0;
      }
      let compared = length
        .saturating_sub(queries[i].n_missing_in_either(&queries[j]))
        .max(1);
      let p = queries[i].distance(&queries[j], reference).to_f64_exact() / compared.to_f64_exact();
      jukes_cantor_distance(p, n_states)
    }));
  }
  Ok(distances)
}

pub(crate) fn neighbor_joining(
  distances: Vec<f64>,
  n_tips: usize,
  top_hits: usize,
  phase: &Phase<'_>,
) -> Result<(Graph, BTreeMap<GraphNodeKey, usize>), Report> {
  let mut graph = Graph::new();
  let mut samples = BTreeMap::new();
  let mut nodes = (0..n_tips)
    .map(|sample| {
      let node = graph.add_node();
      samples.insert(node, sample);
      node
    })
    .collect_vec();
  let mut joining = Joining::new(distances, n_tips, top_hits);
  while joining.active.len() > 3 {
    phase.step(n_tips - joining.active.len(), n_tips.saturating_sub(3))?;
    let (first, second) = joining.select_pair(phase.cancel())?;
    let joined = graph.add_node();
    graph.add_edge(joined, nodes[first])?;
    graph.add_edge(joined, nodes[second])?;
    joining.join(first, second);
    nodes[first] = joined;
  }
  let root = graph.add_node();
  for &remaining in &joining.active {
    graph.add_edge(root, nodes[remaining])?;
  }
  graph.build()?;
  Ok((graph, samples))
}

struct Joining {
  n_tips: usize,
  top_hits: usize,
  dist: Vec<f64>,
  sums: Vec<f64>,
  active: Vec<usize>,
  alive: Vec<bool>,
  hits: Vec<Vec<usize>>,
  best: Vec<Option<usize>>,
}

impl Joining {
  fn new(dist: Vec<f64>, n_tips: usize, top_hits: usize) -> Self {
    let active = (0..n_tips).collect_vec();
    let sums = dist
      .chunks(n_tips.max(1))
      .map(|row| row.iter().sum::<f64>())
      .collect_vec();
    Self {
      n_tips,
      top_hits,
      dist,
      sums,
      active,
      alive: vec![true; n_tips],
      hits: vec![vec![]; n_tips],
      best: vec![None; n_tips],
    }
  }

  fn q(&self, a: usize, b: usize) -> f64 {
    let size = self.active.len().to_f64_exact();
    (size - 2.0) * self.dist[a * self.n_tips + b] - self.sums[a] - self.sums[b]
  }

  fn select_pair(&mut self, cancel: &dyn Cancel) -> Result<(usize, usize), Report> {
    let refresh = (self.n_tips - self.active.len()).is_multiple_of(self.top_hits);
    let stale = self
      .active
      .iter()
      .copied()
      .filter(|&a| refresh || !self.hits[a].iter().any(|&b| self.alive[b]))
      .collect_vec();
    let fresh = stale
      .par_iter()
      .map(|&a| {
        cancel.check()?;
        Ok(best_partners(
          a,
          &self.active,
          self.active.len(),
          self.top_hits,
          &self.dist,
          &self.sums,
        ))
      })
      .collect::<Result<Vec<_>, Report>>()?;
    for (a, list) in izip!(stale, fresh) {
      self.hits[a] = list;
      self.best[a] = None;
    }
    for index in 0..self.active.len() {
      let a = self.active[index];
      if self.best[a].is_none_or(|b| !self.alive[b]) {
        self.best[a] = self.hits[a]
          .iter()
          .copied()
          .filter(|&b| self.alive[b] && b != a)
          .min_by(|&x, &y| self.q(a, x).total_cmp(&self.q(a, y)).then(x.cmp(&y)));
      }
    }
    let (_, first, second) = self
      .active
      .iter()
      .filter_map(|&a| self.best[a].map(|b| (self.q(a, b), a.min(b), a.max(b))))
      .min_by(|x, y| x.0.total_cmp(&y.0).then((x.1, x.2).cmp(&(y.1, y.2))))
      .ok_or_else(|| make_internal_report!("Neighbor joining found no pair to join"))?;
    Ok((first, second))
  }

  fn join(&mut self, first: usize, second: usize) {
    let n = self.n_tips;
    self.alive[second] = false;
    self.active.retain(|&other| other != second);
    let mut joined_sum = 0.0;
    for &other in &self.active {
      if other != first {
        let value =
          0.5 * (self.dist[first * n + other] + self.dist[second * n + other] - self.dist[first * n + second]);
        self.sums[other] += value - self.dist[first * n + other] - self.dist[second * n + other];
        joined_sum += value;
        self.dist[first * n + other] = value;
        self.dist[other * n + first] = value;
      }
    }
    self.sums[first] = joined_sum;
    let candidates = self.hits[first]
      .iter()
      .chain(&self.hits[second])
      .copied()
      .filter(|&b| self.alive[b] && b != first)
      .sorted_unstable()
      .dedup()
      .collect_vec();
    self.hits[first] = best_partners(
      first,
      &candidates,
      self.active.len(),
      self.top_hits,
      &self.dist,
      &self.sums,
    );
    for partner in self.hits[first].clone() {
      if !self.hits[partner].contains(&first) {
        self.hits[partner].push(first);
      }
      self.best[partner] = None;
    }
    for &other in &self.active {
      if self.best[other].is_some_and(|b| b == first || b == second) {
        self.best[other] = None;
      }
    }
    self.hits[second] = vec![];
  }
}

fn best_partners(
  own: usize,
  candidates: &[usize],
  n_active: usize,
  m: usize,
  dist: &[f64],
  sums: &[f64],
) -> Vec<usize> {
  let n = sums.len();
  let scale = n_active.saturating_sub(2).to_f64_exact();
  let key = |other: usize| scale * dist[own * n + other] - sums[other];
  candidates
    .iter()
    .copied()
    .filter(|&other| other != own)
    .k_smallest_by(m, |&x, &y| key(x).total_cmp(&key(y)))
    .collect()
}
