use crate::alphabet::alphabet::Alphabet;
use crate::build::insert::{Insertee, insert};
use crate::build::mat::Mat;
use crate::build::monitor::{FINISH, Monitor, Phase, REFINE, START};
use crate::build::nj::{jc_distances, neighbor_joining};
use crate::build::params::{NativeNjParams, NativeParsimonyParams};
use crate::build::placement::{Target, place_exhaustive};
use crate::build::query::Query;
use crate::build::rebuild::{RebuildParams, RebuildStats, rebuild_round};
use crate::build::refresh::fitch_refresh;
use crate::build::spr::{SprStats, spr_round};
use crate::cancel::Cancel;
use crate::make_error;
use crate::progress::{LogSink, StageSink};
use crate::{progress_debug, progress_info};
use eyre::Report;
use itertools::{Itertools, izip};
use rand::seq::SliceRandom;
use rayon::iter::{IntoParallelRefIterator, ParallelIterator};
use std::cmp::Reverse;
use std::collections::BTreeSet;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::node_names::{InputNodeNames, NodeNames};
use treetime_graph::reroot::remove_stem_root;
use treetime_io::nwk::NwkParse;
use treetime_primitives::Seq;
use treetime_utils::cast::ToF64Exact;
use treetime_utils::fmt::string::counted;
use treetime_utils::sync::random::get_random_number_generator;

pub(crate) fn build_native_parsimony(
  seqs: &[Seq],
  names: &[String],
  alphabet: &Alphabet,
  params: &NativeParsimonyParams,
  seed: u64,
  cancel: &dyn Cancel,
  stages: &dyn StageSink,
) -> Result<NativeTree, Report> {
  let built = build_mat(seqs, alphabet, &params.build_params(seed), Monitor::new(cancel, stages))?;
  mat_to_tree(built, names)
}

pub(crate) fn build_native_nj(
  seqs: &[Seq],
  names: &[String],
  alphabet: &Alphabet,
  params: &NativeNjParams,
  seed: u64,
  cancel: &dyn Cancel,
  stages: &dyn StageSink,
) -> Result<NativeTree, Report> {
  let built = build_mat(
    seqs,
    alphabet,
    &params.build_params(seqs.len(), seed),
    Monitor::new(cancel, stages),
  )?;
  mat_to_tree(built, names)
}

#[derive(Debug)]
pub(crate) struct NativeTree {
  pub(crate) tree: NwkParse,
  pub(crate) stats: BuildStats,
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct BuildStats {
  pub(crate) placement_parsimony: usize,
  pub(crate) final_parsimony: usize,
  pub(crate) replaced_in_batch: usize,
  pub(crate) visited: usize,
  pub(crate) spr: Vec<SprStats>,
  pub(crate) rebuild: Vec<RebuildStats>,
  pub(crate) collapsed_edges: usize,
  pub(crate) tied_placements: usize,
  pub(crate) tied_targets: usize,
}

impl BuildStats {
  pub(crate) fn log(&self, log: &dyn LogSink) {
    progress_info!(
      log,
      "The tree search started at parsimony score {} and ended at {} after {}, with {}, {}, and {}",
      self.placement_parsimony,
      self.final_parsimony,
      counted(self.spr.len(), "refinement round"),
      counted(self.spr.iter().map(|round| round.moves).sum(), "subtree move"),
      counted(
        self.rebuild.iter().map(|round| round.improved).sum(),
        "improved local rebuild"
      ),
      counted(self.collapsed_edges, "collapsed internal edge")
    );
    if self.visited > 0 {
      progress_debug!(
        log,
        "Placement visited {} candidate positions; {} placed again within their batch; {} had several best positions ({} in total)",
        self.visited,
        counted(self.replaced_in_batch, "sample"),
        counted(self.tied_placements, "sample"),
        self.tied_targets
      );
    }
    for (round, spr) in self.spr.iter().enumerate() {
      progress_debug!(
        log,
        "Refinement round {}: parsimony score {} to {}; {} tried, {} moved with gain {}, {} with several best targets ({} in total), {} candidate positions visited",
        round + 1,
        spr.parsimony_before,
        spr.parsimony_after,
        counted(spr.tried, "subtree"),
        spr.moves,
        spr.gain,
        spr.tied,
        spr.tied_targets,
        spr.visited
      );
      if let Some(rebuild) = self.rebuild.get(round) {
        progress_debug!(
          log,
          "Refinement round {}: {} tried, {} improved with gain {}, {} above the leaf limit",
          round + 1,
          counted(rebuild.tried, "local rebuild"),
          rebuild.improved,
          rebuild.gain,
          rebuild.too_large
        );
      }
    }
  }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct BuildParams {
  pub(crate) start: Start,
  pub(crate) refine: RefineParams,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Start {
  Placement { order: SampleOrder, batch_size: usize },
  NeighborJoining { top_hits: usize },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum SampleOrder {
  Input,
  FewestMissingFirst,
  Random { seed: u64 },
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct RefineParams {
  pub(crate) spr_rounds: usize,
  pub(crate) fitch_refresh: bool,
  pub(crate) rebuild: Option<RebuildParams>,
}

#[derive(Debug)]
pub(crate) struct BuiltMat {
  pub(crate) mat: Mat,
  pub(crate) stats: BuildStats,
}

pub(crate) fn build_mat(
  seqs: &[Seq],
  alphabet: &Alphabet,
  params: &BuildParams,
  monitor: Monitor<'_>,
) -> Result<BuiltMat, Report> {
  let reference = consensus(seqs, alphabet)?;
  let queries = encode_queries(seqs, &reference, alphabet, monitor.cancel())?;
  let mut stats = BuildStats::default();
  let mat = match params.start {
    Start::Placement { order, batch_size } => {
      let order = sample_order(&queries, order);
      let mut mat = Mat::new(reference);
      let phase = monitor.phase("Placing samples", START);
      place_samples(&mut mat, &queries, &order, batch_size, &phase, &mut stats)?;
      mat
    },
    Start::NeighborJoining { top_hits } => {
      let distances = jc_distances(
        &queries,
        &reference,
        alphabet.n_canonical(),
        &monitor.phase("Computing distances", START.part(0, 3)),
      )?;
      let phase = monitor.phase("Joining neighbors", START.part(1, 3));
      let (graph, samples) = neighbor_joining(distances, seqs.len(), top_hits, &phase)?;
      let root = graph.root_key()?;
      fitch_refresh(
        Mat::from_parts(graph, root, reference.clone(), vec![], samples),
        &queries,
        &reference,
        alphabet,
        &monitor.phase("Reconstructing ancestral states", START.part(2, 3)),
      )?
    },
  };
  stats.placement_parsimony = mat.parsimony();
  refine_mat(mat, seqs, alphabet, &params.refine, monitor, stats)
}

pub(crate) fn place_samples(
  mat: &mut Mat,
  queries: &[Query],
  order: &[usize],
  batch_size: usize,
  phase: &Phase<'_>,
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

  let cancel = phase.cancel();
  let mut placed = order.len() - rest.len();
  for batch in rest.chunks(batch_size) {
    phase.step(placed, order.len())?;
    let placements = batch
      .par_iter()
      .map(|&sample| {
        cancel.check()?;
        place_exhaustive(mat, &queries[sample], None)
      })
      .collect::<Result<Vec<_>, Report>>()?;
    let mut touched: BTreeSet<GraphNodeKey> = BTreeSet::new();
    for (&sample, placement) in izip!(batch, placements) {
      cancel.check()?;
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
    placed += batch.len();
  }
  Ok(())
}

fn refine_mat(
  mut mat: Mat,
  seqs: &[Seq],
  alphabet: &Alphabet,
  params: &RefineParams,
  monitor: Monitor<'_>,
  mut stats: BuildStats,
) -> Result<BuiltMat, Report> {
  let mut queries = encode_queries(seqs, mat.reference(), alphabet, monitor.cancel())?;
  let start = mat.parsimony();
  for round in 0..params.spr_rounds {
    let span = REFINE.part(round, params.spr_rounds);
    let number = round + 1;
    if params.fitch_refresh {
      let frame = mat.reference().clone();
      let phase = monitor.phase(
        format!("Reconstructing ancestral states (round {number})"),
        span.part(0, 3),
      );
      mat = fitch_refresh(mat, &queries, &frame, alphabet, &phase)?;
      queries = encode_queries(seqs, mat.reference(), alphabet, monitor.cancel())?;
    }
    let phase = monitor.phase(
      format!("Pruning and regrafting subtrees (round {number})"),
      span.part(1, 3),
    );
    let mut round_stats = spr_round(&mut mat, &queries, &phase)?;
    if let Some(rebuild) = &params.rebuild {
      let phase = monitor.phase(format!("Rebuilding local subtrees (round {number})"), span.part(2, 3));
      stats
        .rebuild
        .push(rebuild_round(&mut mat, seqs, alphabet, rebuild, &phase)?);
    }
    round_stats.parsimony_before = stats.spr.last().map_or(start, |last| last.parsimony_after);
    round_stats.parsimony_after = mat.parsimony();
    stats.spr.push(round_stats);
    if round_stats.parsimony_after >= round_stats.parsimony_before {
      break;
    }
  }
  if params.fitch_refresh {
    let frame = mat.reference().clone();
    let phase = monitor.phase("Reconstructing ancestral states", FINISH);
    let queries = encode_queries(seqs, &frame, alphabet, phase.cancel())?;
    mat = fitch_refresh(mat, &queries, &frame, alphabet, &phase)?;
  }
  stats.collapsed_edges = mat.collapse_empty_internal_edges()?;
  stats.final_parsimony = mat.parsimony();
  Ok(BuiltMat { mat, stats })
}

pub(crate) fn encode_queries(
  seqs: &[Seq],
  reference: &Seq,
  alphabet: &Alphabet,
  cancel: &dyn Cancel,
) -> Result<Vec<Query>, Report> {
  seqs
    .par_iter()
    .map(|seq| {
      cancel.check()?;
      Ok(Query::from_seq(seq, reference, alphabet))
    })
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

pub(crate) fn consensus(seqs: &[Seq], alphabet: &Alphabet) -> Result<Seq, Report> {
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

pub(crate) fn mat_to_tree(built: BuiltMat, sample_names: &[String]) -> Result<NativeTree, Report> {
  let BuiltMat { mat, stats } = built;
  let length = mat.reference().len().to_f64_exact();
  let root = mat.root();
  let (mut graph, subs, samples) = mat.into_parts();
  graph.build()?;
  remove_stem_root(&mut graph, root)?;
  let input_names = samples
    .iter()
    .map(|(&node, &sample)| (node, sample_names.get(sample).cloned()))
    .collect();
  let InputNodeNames {
    names,
    unnamed_nodes,
    duplicate_names,
  } = NodeNames::from_input(input_names, &graph)?;
  let branch_lengths = graph
    .get_edges()
    .map(|edge| {
      let count = subs.get(edge.key().as_usize()).map_or(0, Vec::len);
      (edge.key(), Some(count.to_f64_exact() / length))
    })
    .collect();
  Ok(NativeTree {
    tree: NwkParse {
      graph,
      names,
      unnamed_nodes,
      branch_lengths,
      duplicate_names,
    },
    stats,
  })
}
