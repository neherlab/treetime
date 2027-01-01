use crate::alphabet::alphabet::Alphabet;
use crate::build::costs::{ProfiledCosts, RateModel};
use crate::build::counts::{ColumnAssignment, collect_mat_mutation_stats};
use crate::build::insert::{Insertee, insert};
use crate::build::mat::Mat;
use crate::build::monitor::{FINISH, Monitor, Phase, REFINE, START};
use crate::build::nj::{jc_distances, neighbor_joining};
use crate::build::params::{NativeNjParams, NativeParsimonyParams, ParsimonyScoring};
use crate::build::placement::{Target, place_exhaustive};
use crate::build::query::Query;
use crate::build::rebuild::{RebuildParams, RebuildStats, rebuild_round};
use crate::build::refresh::fitch_refresh;
use crate::build::samples::Samples;
use crate::build::spr::{SprStats, spr_round};
use crate::cancel::Cancel;
use crate::gtr::get_gtr::GtrModel;
use crate::gtr::infer_gtr::common::GtrSharing;
use crate::make_error;
use crate::partition::hypervariable::{HypervariableParams, refine_plans_with_hypervariable};
use crate::partition::resolve::{PartitionLayout, PartitionPlan};
use crate::progress::{LogSink, StageSink};
use crate::reroot::date_free::{LengthsAdvice, reroot_date_free};
use crate::reroot::params::{RerootMethod, RerootSpec};
use crate::{progress_debug, progress_info};
use eyre::Report;
use itertools::{Itertools, izip};
use rand::seq::SliceRandom;
use rayon::iter::{IntoParallelRefIterator, IntoParallelRefMutIterator, ParallelIterator};
use std::collections::BTreeSet;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::node::GraphNodeKey;
use treetime_graph::node_names::{InputNodeNames, NodeNames};
use treetime_graph::reroot::remove_stem_root;
use treetime_io::nwk::NwkParse;
use treetime_primitives::Seq;
use treetime_utils::cast::ToF64Exact;
use treetime_utils::fmt::string::counted;
use treetime_utils::sync::random::get_random_number_generator;

#[expect(clippy::too_many_arguments, reason = "builder pipeline entry point")]
pub(crate) fn build_native_parsimony(
  samples: Samples,
  alphabet: &Alphabet,
  params: &NativeParsimonyParams,
  seed: u64,
  base_partitions: Option<&[PartitionPlan]>,
  cancel: &dyn Cancel,
  stages: &dyn StageSink,
  log: &dyn LogSink,
) -> Result<NativeTree, Report> {
  let built = build_mat(
    samples,
    alphabet,
    &params.build_params(seed),
    base_partitions,
    Monitor::new(cancel, stages),
    log,
  )?;
  mat_to_tree(built)
}

pub(crate) fn build_native_nj(
  samples: Samples,
  alphabet: &Alphabet,
  params: &NativeNjParams,
  seed: u64,
  cancel: &dyn Cancel,
  stages: &dyn StageSink,
  log: &dyn LogSink,
) -> Result<NativeTree, Report> {
  let params = params.build_params(samples.len(), seed);
  let built = build_mat(samples, alphabet, &params, None, Monitor::new(cancel, stages), log)?;
  mat_to_tree(built)
}

pub(crate) fn build_mat(
  samples: Samples,
  alphabet: &Alphabet,
  params: &BuildParams,
  base_partitions: Option<&[PartitionPlan]>,
  monitor: Monitor<'_>,
  log: &dyn LogSink,
) -> Result<BuiltMat, Report> {
  let observed = samples.observed_columns();
  let Samples {
    names,
    alphabet: sample_alphabet,
    reference,
    mut queries,
  } = samples;
  let mut stats = BuildStats::default();
  let uniform = ProfiledCosts::uniform();
  let mat = match params.start {
    Start::Placement { order, batch_size } => {
      let order = sample_order(&queries, order);
      let mut mat = Mat::new(reference.clone());
      let phase = monitor.phase("Placing samples", START);
      place_samples(&mut mat, &queries, &order, batch_size, &uniform, &phase, &mut stats)?;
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
      let (graph, samples) = neighbor_joining(distances, queries.len(), top_hits, &phase)?;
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
  rebase_queries(&mut queries, &reference, mat.reference());
  stats.placement_parsimony = mat.parsimony();
  let (mat, stats, queries, partitions) = refine_mat(
    mat,
    queries,
    alphabet,
    &params.refine,
    base_partitions,
    &observed,
    monitor,
    log,
    stats,
  )?;
  let samples = Samples {
    names,
    alphabet: sample_alphabet,
    reference: mat.reference().clone(),
    queries,
  };
  Ok(BuiltMat {
    mat,
    stats,
    samples,
    partitions,
  })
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

pub(crate) fn place_samples(
  mat: &mut Mat,
  queries: &[Query],
  order: &[usize],
  batch_size: usize,
  costs: &ProfiledCosts,
  phase: &Phase<'_>,
  stats: &mut BuildStats,
) -> Result<(), Report> {
  let rest = if mat.samples().is_empty() {
    let Some((&first, rest)) = order.split_first() else {
      return make_error!("Cannot build a tree without sequences");
    };
    let root = mat.root();
    insert(mat, &queries[first], Target::Node(root), Insertee::Sample(first), costs)?;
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
        place_exhaustive(mat, &queries[sample], None, costs)
      })
      .collect::<Result<Vec<_>, Report>>()?;
    let mut touched: BTreeSet<GraphNodeKey> = BTreeSet::new();
    for (&sample, placement) in izip!(batch, placements) {
      cancel.check()?;
      let query = &queries[sample];
      let placement = if is_stale(mat, placement.target, &touched) {
        stats.replaced_in_batch += 1;
        place_exhaustive(mat, query, None, costs)?
      } else {
        placement
      };
      stats.visited += placement.visited;
      if placement.n_best > 1 {
        stats.tied_placements += 1;
        stats.tied_targets += placement.n_best;
      }
      let inserted = insert(mat, query, placement.target, Insertee::Sample(sample), costs)?;
      touched.extend(inserted.touched);
    }
    placed += batch.len();
  }
  Ok(())
}

#[expect(clippy::too_many_arguments, reason = "refinement coordinates MAT, queries, partitions, observed mask, monitor and log")]
fn refine_mat(
  mut mat: Mat,
  mut queries: Vec<Query>,
  alphabet: &Alphabet,
  params: &RefineParams,
  base_partitions: Option<&[PartitionPlan]>,
  observed: &[bool],
  monitor: Monitor<'_>,
  log: &dyn LogSink,
  mut stats: BuildStats,
) -> Result<(Mat, BuildStats, Vec<Query>, Option<Vec<PartitionPlan>>), Report> {
  let start = mat.parsimony();
  let mut converged_balls = BTreeSet::new();
  let mut already_refreshed_round0 = false;

  if params.reroot_before_refine && params.spr_rounds > 0 {
    mat = reroot_mat_min_dev(mat, log)?;
    let frame = mat.reference().clone();
    let phase = monitor.phase("Reconstructing ancestral states (round 1)", REFINE.part(0, params.spr_rounds).part(0, 3));
    mat = fitch_refresh(mat, &queries, &frame, alphabet, &phase)?;
    rebase_queries(&mut queries, &frame, mat.reference());
    already_refreshed_round0 = true;
  } else if (params.scoring != ParsimonyScoring::Uniform || params.hypervariable_partition)
    && params.fitch_refresh
    && params.spr_rounds > 0
  {
    let frame = mat.reference().clone();
    let phase = monitor.phase("Reconstructing ancestral states (round 1)", REFINE.part(0, params.spr_rounds).part(0, 3));
    mat = fitch_refresh(mat, &queries, &frame, alphabet, &phase)?;
    rebase_queries(&mut queries, &frame, mat.reference());
    already_refreshed_round0 = true;
  }

  let (costs, hyper_sites, mut finalized_plans) =
    if params.scoring != ParsimonyScoring::Uniform && params.spr_rounds > 0 {
      compile_refinement_costs(&mat, alphabet, params, base_partitions, observed, log)?
    } else {
      (ProfiledCosts::uniform(), 0, base_partitions.map(<[PartitionPlan]>::to_vec))
    };
  stats.hypervariable_sites = hyper_sites;

  let mut prev_score = (!costs.is_uniform()).then(|| (costs.tree_score(&mat), mat.parsimony()));

  for round in 0..params.spr_rounds {
    let span = REFINE.part(round, params.spr_rounds);
    let number = round + 1;
    let should_refresh = params.fitch_refresh && !(round == 0 && already_refreshed_round0);
    if should_refresh {
      let phase = monitor.phase(
        format!("Reconstructing ancestral states (round {number})"),
        span.part(0, 3),
      );
      mat = refresh_mat(mat, &mut queries, alphabet, &costs, &phase)?;
    }

    let phase = monitor.phase(
      format!("Pruning and regrafting subtrees (round {number})"),
      span.part(1, 3),
    );
    let mut round_stats = spr_round(&mut mat, &queries, &costs, &phase)?;
    if let Some(rebuild) = &params.rebuild {
      let phase = monitor.phase(format!("Rebuilding local subtrees (round {number})"), span.part(2, 3));
      stats.rebuild.push(rebuild_round(
        &mut mat,
        &queries,
        rebuild,
        &costs,
        &mut converged_balls,
        &phase,
      )?);
    }
    round_stats.parsimony_before = stats.spr.last().map_or(start, |last| last.parsimony_after);
    round_stats.parsimony_after = mat.parsimony();
    stats.spr.push(round_stats);

    if costs.is_uniform() {
      if round_stats.parsimony_after >= round_stats.parsimony_before {
        break;
      }
    } else {
      let after = (costs.tree_score(&mat), mat.parsimony());
      let improved = prev_score.is_none_or(|before| {
        let gain = before.0.saturating_sub(after.0);
        let min_gain = 128_i64.max(before.0.div_euclid(50_000));
        gain >= min_gain || (after.0 == before.0 && after.1 < before.1)
      });
      prev_score = Some(after);
      if !improved {
        break;
      }
    }
  }

  if params.fitch_refresh {
    let phase = monitor.phase("Reconstructing ancestral states", FINISH);
    mat = refresh_mat(mat, &mut queries, alphabet, &costs, &phase)?;
  }
  stats.collapsed_edges = mat.collapse_empty_internal_edges()?;
  stats.final_parsimony = mat.parsimony();

  // If hypervariable discovery was requested without profiled refinement (e.g. Uniform scoring or
  // zero refinement rounds), finalize the discovered partition layout on the finished MAT so
  // callers always receive a consistent `BuiltTree::partitions`.
  if params.hypervariable_partition && (params.scoring == ParsimonyScoring::Uniform || params.spr_rounds == 0) {
    let (plans, discovered_sites) = discover_final_plans(&mat, alphabet, base_partitions, observed)?;
    stats.hypervariable_sites = discovered_sites;
    finalized_plans = Some(plans);
  }

  Ok((mat, stats, queries, finalized_plans))
}

fn discover_final_plans(
  mat: &Mat,
  alphabet: &Alphabet,
  base_partitions: Option<&[PartitionPlan]>,
  observed: &[bool],
) -> Result<(Vec<PartitionPlan>, usize), Report> {
  let seq_len = mat.reference().len();
  let base_plans = match base_partitions {
    Some(plans) if !plans.is_empty() => plans.to_vec(),
    _ => vec![PartitionPlan {
      layout: PartitionLayout::whole(1, seq_len),
      model: GtrModel::default(),
    }],
  };
  let assignment = ColumnAssignment::from_plans(seq_len, &base_plans)?;
  let mat_stats = collect_mat_mutation_stats(mat, alphabet, &assignment, Some(observed))?;
  let alignment = base_plans[0].layout.alignment;
  let discovery = refine_plans_with_hypervariable(
    &base_plans,
    alignment,
    seq_len,
    &mat_stats.site_hits,
    Some(observed),
    &HypervariableParams::default(),
  )?;
  let hyper_sites = discovery.hypervariable_columns.len();
  Ok((discovery.plans, hyper_sites))
}

fn compile_refinement_costs(
  mat: &Mat,
  alphabet: &Alphabet,
  params: &RefineParams,
  base_partitions: Option<&[PartitionPlan]>,
  observed: &[bool],
  log: &dyn LogSink,
) -> Result<(ProfiledCosts, usize, Option<Vec<PartitionPlan>>), Report> {
  let seq_len = mat.reference().len();
  let base_plans = match base_partitions {
    Some(plans) if !plans.is_empty() => plans.to_vec(),
    _ => vec![PartitionPlan {
      layout: PartitionLayout::whole(1, seq_len),
      model: GtrModel::default(),
    }],
  };
  let mut assignment = ColumnAssignment::from_plans(seq_len, &base_plans)?;
  let mut mat_stats = collect_mat_mutation_stats(mat, alphabet, &assignment, Some(observed))?;
  let mut hyper_partition = None;
  let mut hyper_sites = 0_usize;
  let mut finalized_plans = (base_partitions.is_some() || params.hypervariable_partition).then(|| base_plans.clone());

  if params.hypervariable_partition {
    let alignment = base_plans[0].layout.alignment;
    let discovery = refine_plans_with_hypervariable(
      &base_plans,
      alignment,
      seq_len,
      &mat_stats.site_hits,
      Some(observed),
      &HypervariableParams::default(),
    )?;
    if let Some(hyper_idx) = discovery.hypervariable_partition_index {
      hyper_sites = discovery.hypervariable_columns.len();
      assignment = ColumnAssignment::from_plans(seq_len, &discovery.plans)?;
      mat_stats = collect_mat_mutation_stats(mat, alphabet, &assignment, Some(observed))?;
      hyper_partition = Some(hyper_idx);
    }
    finalized_plans = Some(discovery.plans);
  }

  let rate_model = match params.scoring {
    ParsimonyScoring::Uniform => return Ok((ProfiledCosts::uniform(), 0, finalized_plans)),
    ParsimonyScoring::ProfiledDirected => RateModel::Directed,
    ParsimonyScoring::ProfiledGtr => RateModel::ReversibleGtr {
      sharing: GtrSharing::default(),
    },
  };

  let costs = ProfiledCosts::compile(&mat_stats, alphabet, &assignment, hyper_partition, rate_model, 1, log)?;
  Ok((costs, hyper_sites, finalized_plans))
}

fn refresh_mat(
  mat: Mat,
  queries: &mut [Query],
  alphabet: &Alphabet,
  costs: &ProfiledCosts,
  phase: &Phase<'_>,
) -> Result<Mat, Report> {
  let frame = mat.reference().clone();
  if costs.is_uniform() {
    let refreshed = fitch_refresh(mat, queries, &frame, alphabet, phase)?;
    rebase_queries(queries, &frame, refreshed.reference());
    return Ok(refreshed);
  }
  // Guarded Fitch refresh under profiled scoring: only adopt if it strictly improves `(score, parsimony)`.
  let before = (costs.tree_score(&mat), mat.parsimony());
  let candidate = fitch_refresh(mat.clone(), queries, &frame, alphabet, phase)?;
  let after = (costs.tree_score(&candidate), candidate.parsimony());
  if after < before {
    rebase_queries(queries, &frame, candidate.reference());
    Ok(candidate)
  } else {
    Ok(mat)
  }
}

fn reroot_mat_min_dev(mat: Mat, log: &dyn LogSink) -> Result<Mat, Report> {
  if mat.samples().len() < 3 || mat.parsimony() == 0 {
    return Ok(mat);
  }
  let reference = mat.reference().clone();
  let old_root = mat.root();
  let (mut graph, subs, samples) = mat.into_parts();
  graph.build()?;
  remove_stem_root(&mut graph, old_root)?;
  let mut branch_lengths: EdgeMap<Option<f64>> = graph
    .get_edges()
    .map(|edge| {
      let count = subs.get(edge.key().as_usize()).map_or(0, Vec::len);
      (edge.key(), Some(count.to_f64_exact()))
    })
    .collect();
  let mut names = NodeNames::from_input(NodeMap::new(), &graph)?.names;
  let result = reroot_date_free(
    &mut graph,
    &mut branch_lengths,
    &RerootSpec::Method(RerootMethod::MinDev),
    &|_| false,
    LengthsAdvice::InitialBranchLengths,
    &mut names,
    log,
  )?;
  // Callers immediately run `fitch_refresh` to reconstruct directed substitutions on the rerooted graph.
  Ok(Mat::from_parts(graph, result.new_root_key, reference, vec![], samples))
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct RefineParams {
  pub(crate) spr_rounds: usize,
  pub(crate) fitch_refresh: bool,
  pub(crate) rebuild: Option<RebuildParams>,
  pub(crate) scoring: ParsimonyScoring,
  pub(crate) hypervariable_partition: bool,
  pub(crate) reroot_before_refine: bool,
}

pub(crate) fn rebase_queries(queries: &mut [Query], from: &Seq, to: &Seq) {
  let changed = izip!(from.iter(), to.iter())
    .positions(|(from, to)| from != to)
    .collect_vec();
  if changed.is_empty() {
    return;
  }
  queries
    .par_iter_mut()
    .for_each(|query| query.rebase(from, to, &changed));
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

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum SampleOrder {
  Input,
  FewestMissingFirst,
  Random { seed: u64 },
}

pub(crate) fn mat_to_tree(built: BuiltMat) -> Result<NativeTree, Report> {
  let BuiltMat {
    mat,
    stats,
    samples,
    partitions,
  } = built;
  let length = mat.reference().len().to_f64_exact();
  let root = mat.root();
  let (mut graph, subs, leaf_samples) = mat.into_parts();
  graph.build()?;
  remove_stem_root(&mut graph, root)?;
  let input_names = leaf_samples
    .iter()
    .map(|(&node, &sample)| (node, samples.names.get(sample).cloned()))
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
    samples,
    partitions,
  })
}

#[derive(Debug)]
pub(crate) struct NativeTree {
  pub(crate) tree: NwkParse,
  pub(crate) stats: BuildStats,
  pub(crate) samples: Samples,
  pub(crate) partitions: Option<Vec<PartitionPlan>>,
}

#[derive(Debug)]
pub(crate) struct BuiltMat {
  pub(crate) mat: Mat,
  pub(crate) stats: BuildStats,
  pub(crate) samples: Samples,
  pub(crate) partitions: Option<Vec<PartitionPlan>>,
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
  pub(crate) hypervariable_sites: usize,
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
    if self.hypervariable_sites > 0 {
      progress_info!(
        log,
        "Hypervariable discovery assigned {} to a separate partition",
        counted(self.hypervariable_sites, "site")
      );
    }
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
