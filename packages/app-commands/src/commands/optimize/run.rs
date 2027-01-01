use crate::commands::optimize::args::TreetimeOptimizeArgs;
use crate::commands::shared::gtr_output::{partition_models, write_gtr_output};
use crate::commands::shared::model::check_final_partition_rates;
use crate::commands::shared::partition_output::write_partition_layout_output;
use crate::commands::shared::seed::SeedArgs;
use crate::commands::shared::segment_outputs::{segment_graphs, write_whole_graph_outputs};
use crate::commands::shared::sequence_inputs::{TreeAndSources, TreeSource, read_tree_input_and_sources};
use crate::commands::shared::tree_builder::BUILD_TREE_RANDOM_STEP;
use app_output::annotated_graph::{AnnotatedGraph, Divergence, TreeSequences};
use app_output::augur_node_data_refine::{RefineRun, total_mutation_counts, write_augur_node_data_refine};
use app_output::command_outputs::CommandKind;
use app_output::mutation_filter::UnknownMutationFilter;
use app_output::optimize_trace::write_optimize_trace_file;
use app_output::output_plan::{OutputSelection, ResolvedOutputs};
use app_output::tree_output::{write_run_tree_outputs, write_tree_outputs_per_alignment};
use eyre::Report;
use std::collections::BTreeMap;
use treetime::cancel::Cancel;
use treetime::gtr::get_gtr::BranchLengthUnit;
use treetime::optimize::pipeline::{self, OptimizeInput, OptimizeParams};
use treetime::partition::result::AlignmentSequences;
use treetime::partition::split::SequenceInput;
use treetime::progress::{LogSink, StageSink};
use treetime::progress_info;
use treetime::seq::mutation::Mutation;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;
use treetime_graph::node_names::NodeNames;
use treetime_io::nwk::NwkParse;
use treetime_primitives::Seq;
use treetime_utils::make_internal_error;

pub fn run_optimize(
  args: &TreetimeOptimizeArgs,
  cancel: &dyn Cancel,
  stages: &dyn StageSink,
  log: &dyn LogSink,
) -> Result<(), Report> {
  let resolved = args.outputs.resolve()?;
  let random_steps = args.tree_input.is_build().then_some(BUILD_TREE_RANDOM_STEP);
  let seed = SeedArgs::resolve(args.seed, random_steps.as_slice(), log);

  let (
    TreeAndSources {
      tree,
      tree_build,
      sources,
      partitions,
      share_groups,
    },
    scopes,
  ) = read_tree_input_and_sources(
    &TreeSource {
      input: &args.tree_input,
      newick_dialect: args.newick_dialect,
      seed,
      inferred_tree: resolved.path(OutputSelection::InferredTreeNwk),
    },
    &args.sequences,
    &args.model,
    cancel,
    stages,
    log,
  )?;
  check_final_partition_rates(args.partition_rates_given, partitions.len())?;
  let NwkParse {
    graph,
    names,
    branch_lengths,
    ..
  } = tree;
  let exported_partitions = resolved
    .path(OutputSelection::Partitions)
    .is_some()
    .then(|| partitions.clone());
  let sequences = SequenceInput {
    alignments: sources.into_iter().map(|source| source.source).collect(),
    partitions,
    share_groups: share_groups.clone(),
  };

  let params = OptimizeParams {
    dense: args.dense,
    initial_guess: args.initial_branch_lengths,
    reroot_spec: args
      .reroot
      .as_ref()
      .map(|reroot| reroot.spec(&graph, &names))
      .transpose()?,
    loop_settings: args.loop_settings,
  };

  let input = OptimizeInput {
    graph,
    names,
    sequences,
    branch_lengths,
    scopes: scopes.clone(),
  };

  let output = pipeline::run(&params, input, cancel, stages, log).map_err(|err| err.into_report())?;
  let pipeline::OptimizeOutput {
    mut graph,
    alignments: mut results,
    partitions,
    branch_lengths,
    names,
    trace,
  } = output;
  let models = partition_models(
    &partitions,
    &results,
    BranchLengthUnit::SubstitutionsPerSite,
    None,
    &share_groups,
  )?;
  let topology_order = args.topology_order.resolve(&graph, &names, None, args.newick_dialect)?;
  topology_order.apply(&mut graph, &names, &branch_lengths)?;
  let segment_graphs = segment_graphs(&graph, scopes.as_ref())?;

  let maps = results
    .iter_mut()
    .map(|result| {
      let Some(sequences) = result.sequences.take() else {
        return make_internal_error!("Optimize returned no reconstructed sequences");
      };
      let filter = UnknownMutationFilter::hiding_unknown(result.alphabet.unknown());
      let result_graph = segment_graphs
        .as_ref()
        .and_then(|graphs| graphs.get(&result.number))
        .unwrap_or(&graph);
      Ok((result.number, optimize_output_maps(result_graph, sequences, filter)?))
    })
    .collect::<Result<BTreeMap<_, _>, Report>>()?;

  stages.report("Writing output", 0.9, "");

  write_gtr_output(&resolved, &models, "no GTR model was fitted", log)?;
  if let Some(exported_partitions) = &exported_partitions {
    write_partition_layout_output(
      &resolved,
      &args.sequences.alignments,
      exported_partitions,
      &share_groups,
      log,
    )?;
  }
  if let Some(path) = resolved.path(OutputSelection::Tracelog) {
    write_optimize_trace_file(path, &trace)?;
    progress_info!(
      log,
      "Wrote the log-likelihood of every iteration to {path}",
      path = path.display()
    );
  }

  let mutation_counts = args
    .mutation_units
    .then(|| total_mutation_counts(maps.values().map(|maps| &maps.edge_mutation_counts)));
  let sequences = results
    .iter()
    .map(|result| {
      let maps = &maps[&result.number];
      let sequences = TreeSequences {
        alphabet: &result.alphabet,
        root_sequence: &maps.root_sequence,
        edge_mutations: &maps.edge_mutations,
        amino_acids: None,
        comment_positions: args.positions,
      };
      (result.number, sequences)
    })
    .collect();
  let trees = OptimizeTrees {
    graph: &graph,
    segment_graphs: segment_graphs.as_ref(),
    names: &names,
    branch_lengths: &branch_lengths,
    sequences: &sequences,
    run: RefineRun {
      alignments: &args.sequences.alignments,
      mutation_counts: mutation_counts.as_ref(),
      input_tree: args.tree_input.tree(),
      clock_model: None,
      tree_build: tree_build.as_ref(),
    },
  };
  write_optimize_trees(&trees, &resolved, log)?;

  stages.report("Done", 1.0, "");

  Ok(())
}

fn write_optimize_trees(
  trees: &OptimizeTrees<'_>,
  resolved: &ResolvedOutputs,
  log: &dyn LogSink,
) -> Result<(), Report> {
  let annotated = AnnotatedGraph {
    graph: trees.graph,
    names: trees.names,
    divergence_branch_lengths: trees.branch_lengths,
    time_branch_lengths: None,
    divergence: Divergence::CumulativeBranchLength,
    sequences: None,
    dates: None,
    traits: None,
  };
  if trees.segment_graphs.is_some() {
    write_whole_graph_outputs(&annotated, resolved, &[OutputSelection::NodeData], log)?;
  } else {
    let tree = write_run_tree_outputs(&annotated, resolved, CommandKind::Optimize, log)?;
    if let (Some(tree), Some(path)) = (&tree, resolved.path(OutputSelection::NodeData)) {
      write_augur_node_data_refine(tree, &trees.run, path)?;
      progress_info!(log, "Wrote augur node data JSON to {path}", path = path.display());
    }
  }
  write_tree_outputs_per_alignment(
    &annotated,
    trees.sequences,
    trees.segment_graphs,
    resolved,
    CommandKind::Optimize,
    log,
  )
}

struct OptimizeTrees<'a> {
  graph: &'a Graph,
  segment_graphs: Option<&'a BTreeMap<usize, Graph>>,
  names: &'a NodeNames,
  branch_lengths: &'a EdgeMap<Option<f64>>,
  sequences: &'a BTreeMap<usize, TreeSequences<'a>>,
  run: RefineRun<'a>,
}

fn optimize_output_maps(
  graph: &Graph,
  sequences: AlignmentSequences,
  filter: UnknownMutationFilter,
) -> Result<OptimizeOutputMaps, Report> {
  let AlignmentSequences {
    root_sequence,
    edge_mutations,
    edge_mutation_counts,
  } = sequences;
  Ok(OptimizeOutputMaps {
    root_sequence,
    edge_mutations: filter.reported_edge_mutations(graph, edge_mutations)?,
    edge_mutation_counts,
  })
}

struct OptimizeOutputMaps {
  root_sequence: Seq,
  edge_mutations: EdgeMap<Vec<Mutation>>,
  edge_mutation_counts: EdgeMap<usize>,
}
