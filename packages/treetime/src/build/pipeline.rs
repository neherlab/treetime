use crate::alphabet::alphabet::Alphabet;
use crate::build::insert::{Insertee, insert};
use crate::build::mat::Mat;
use crate::build::nj::{jc_distances, neighbor_joining};
use crate::build::placement::{Target, place_exhaustive};
use crate::build::query::Query;
use crate::build::rebuild::{RebuildParams, RebuildStats, rebuild_round};
use crate::build::refresh::fitch_refresh;
use crate::build::spr::{SprStats, spr_round};
use crate::make_error;
use eyre::Report;
use itertools::{Itertools, izip};
use rand::seq::SliceRandom;
use rayon::iter::{IntoParallelRefIterator, ParallelIterator};
use std::collections::{BTreeMap, BTreeSet};
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::node_names::NodeNames;
use treetime_graph::reroot::remove_stem_root;
use treetime_primitives::Seq;
use treetime_utils::cast::ToF64Exact;
use treetime_utils::sync::random::get_random_number_generator;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SampleOrder {
  Input,
  FewestMissingFirst,
  Random { seed: u64 },
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BuildParams {
  pub batch_size: usize,
  pub order: SampleOrder,
  pub spr_rounds: usize,
  pub fitch_refresh: bool,
  pub rebuild: Option<RebuildParams>,
  pub initial: InitialTree,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum InitialTree {
  #[default]
  Placement,
  NeighborJoining {
    top_hits: Option<usize>,
  },
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct BuildStats {
  pub placement_parsimony: usize,
  pub final_parsimony: usize,
  pub replaced_in_batch: usize,
  pub visited: usize,
  pub spr: Vec<SprStats>,
  pub rebuild: Vec<RebuildStats>,
  pub collapsed_edges: usize,
  pub tied_placements: usize,
  pub tied_targets: usize,
}

#[derive(Debug)]
pub struct BuiltMat {
  pub mat: Mat,
  pub stats: BuildStats,
}

pub fn build_mat(seqs: &[Seq], alphabet: &Alphabet, params: &BuildParams) -> Result<BuiltMat, Report> {
  if params.batch_size == 0 {
    return make_error!("The placement batch size must be positive");
  }
  let reference = consensus(seqs, alphabet)?;
  let queries = encode_queries(seqs, &reference, alphabet);
  let order = sample_order(&queries, params.order);
  let mut stats = BuildStats::default();
  if let InitialTree::NeighborJoining { top_hits } = params.initial {
    let distances = jc_distances(&queries, &reference, alphabet.n_canonical());
    let (graph, samples) = neighbor_joining(&distances, seqs.len(), top_hits)?;
    let mat = mat_from_tree(graph, samples, seqs, alphabet)?;
    return refine_mat(mat, seqs, alphabet, params, stats);
  }
  let mut mat = Mat::new(reference);
  place_samples(&mut mat, &queries, &order, params, &mut stats)?;
  stats.placement_parsimony = mat.parsimony();
  refine_mat(mat, seqs, alphabet, params, stats)
}

pub(crate) fn place_samples(
  mat: &mut Mat,
  queries: &[Query],
  order: &[usize],
  params: &BuildParams,
  stats: &mut BuildStats,
) -> Result<(), Report> {
  let rest = if mat.samples().is_empty() {
    let Some((&first, rest)) = order.split_first() else {
      return make_error!("Cannot build a tree without sequences");
    };
    let root = mat.root();
    insert(mat, &queries[first], Target::Node(root), Insertee::Sample(first))?;
    rest
  } else {
    order
  };

  for batch in rest.chunks(params.batch_size) {
    let placements = batch
      .par_iter()
      .map(|&sample| place_exhaustive(mat, &queries[sample], None))
      .collect::<Result<Vec<_>, Report>>()?;
    let mut touched: BTreeSet<GraphNodeKey> = BTreeSet::new();
    for (&sample, placement) in izip!(batch, placements) {
      let query = &queries[sample];
      let placement = if is_stale(mat, placement.target, &touched) {
        stats.replaced_in_batch += 1;
        place_exhaustive(mat, query, None)?
      } else {
        placement
      };
      stats.visited += placement.visited;
      if placement.n_best > 1 {
        stats.tied_placements += 1;
        stats.tied_targets += placement.n_best;
      }
      let inserted = insert(mat, query, placement.target, Insertee::Sample(sample))?;
      touched.extend(inserted.touched);
    }
  }
  Ok(())
}

pub fn mat_from_tree(
  graph: Graph,
  samples: BTreeMap<GraphNodeKey, usize>,
  seqs: &[Seq],
  alphabet: &Alphabet,
) -> Result<Mat, Report> {
  let root = graph.root_key()?;
  let reference = consensus(seqs, alphabet)?;
  let queries = encode_queries(seqs, &reference, alphabet);
  fitch_refresh(
    Mat::from_parts(graph, root, reference.clone(), vec![], samples),
    &queries,
    &reference,
    alphabet,
  )
}

pub fn refine_mat(
  mut mat: Mat,
  seqs: &[Seq],
  alphabet: &Alphabet,
  params: &BuildParams,
  mut stats: BuildStats,
) -> Result<BuiltMat, Report> {
  let mut queries = encode_queries(seqs, mat.reference(), alphabet);
  if stats.placement_parsimony == 0 {
    stats.placement_parsimony = mat.parsimony();
  }
  let start = mat.parsimony();
  for _ in 0..params.spr_rounds {
    if params.fitch_refresh {
      let frame = mat.reference().clone();
      mat = fitch_refresh(mat, &queries, &frame, alphabet)?;
      queries = encode_queries(seqs, mat.reference(), alphabet);
    }
    let mut round = spr_round(&mut mat, &queries)?;
    if let Some(rebuild) = &params.rebuild {
      stats.rebuild.push(rebuild_round(&mut mat, seqs, alphabet, rebuild)?);
    }
    round.parsimony_before = stats.spr.last().map_or(start, |last| last.parsimony_after);
    round.parsimony_after = mat.parsimony();
    stats.spr.push(round);
    if round.parsimony_after >= round.parsimony_before {
      break;
    }
  }
  if params.fitch_refresh {
    let frame = mat.reference().clone();
    mat = fitch_refresh(mat, &encode_queries(seqs, &frame, alphabet), &frame, alphabet)?;
  }
  stats.collapsed_edges = mat.collapse_empty_internal_edges()?;
  stats.final_parsimony = mat.parsimony();
  Ok(BuiltMat { mat, stats })
}

pub(crate) fn encode_queries(seqs: &[Seq], reference: &Seq, alphabet: &Alphabet) -> Vec<Query> {
  seqs
    .par_iter()
    .map(|seq| Query::from_seq(seq, reference, alphabet))
    .collect()
}

fn is_stale(mat: &Mat, target: Target, touched: &BTreeSet<GraphNodeKey>) -> bool {
  match target {
    Target::Node(node) => touched.contains(&node),
    Target::Edge(edge) if mat.has_edge(edge) => {
      let (parent, child) = mat.edge_endpoints(edge);
      touched.contains(&parent) || touched.contains(&child)
    },
    Target::Edge(_) => true,
  }
}

fn sample_order(queries: &[Query], order: SampleOrder) -> Vec<usize> {
  let n_samples = queries.len();
  match order {
    SampleOrder::Input => (0..n_samples).collect(),
    SampleOrder::FewestMissingFirst => (0..n_samples)
      .sorted_by_key(|&sample| (queries[sample].n_missing(), sample))
      .collect(),
    SampleOrder::Random { seed } => {
      let mut order = (0..n_samples).collect_vec();
      order.shuffle(&mut get_random_number_generator(seed));
      order
    },
  }
}

pub fn consensus(seqs: &[Seq], alphabet: &Alphabet) -> Result<Seq, Report> {
  let canonical = alphabet.canonical().collect_vec();
  let Some(length) = seqs.first().map(Seq::len) else {
    return make_error!("Cannot compute the consensus of no sequences");
  };
  if let Some(seq) = seqs.iter().find(|seq| seq.len() != length) {
    return make_error!(
      "All sequences must have the same length, found {} and {length}",
      seq.len()
    );
  }
  let mut counts = vec![0_usize; length * canonical.len()];
  for seq in seqs {
    for (pos, state) in seq.as_slice().iter().enumerate() {
      if let Some(index) = canonical.iter().position(|c| c == state) {
        counts[pos * canonical.len() + index] += 1;
      }
    }
  }
  Ok(
    counts
      .chunks(canonical.len())
      .map(|site| canonical[site.iter().position_max().unwrap_or(0)])
      .collect(),
  )
}

#[derive(Debug)]
pub struct BuiltTree {
  pub graph: Graph,
  pub names: NodeNames,
  pub branch_lengths: EdgeMap<Option<f64>>,
}

pub fn mat_to_tree(mat: Mat, sample_names: &[String]) -> Result<BuiltTree, Report> {
  let length = mat.reference().len().to_f64_exact();
  let root = mat.root();
  let (mut graph, subs, samples) = mat.into_parts();
  graph.build()?;
  remove_stem_root(&mut graph, root)?;
  let input_names = samples
    .iter()
    .map(|(&node, &sample)| (node, sample_names.get(sample).cloned()))
    .collect();
  let names = NodeNames::from_input(input_names, &graph)?.names;
  let branch_lengths = graph
    .get_edges()
    .map(|edge| {
      let count = subs.get(edge.key().as_usize()).map_or(0, Vec::len);
      (edge.key(), Some(count.to_f64_exact() / length))
    })
    .collect();
  Ok(BuiltTree {
    graph,
    names,
    branch_lengths,
  })
}
