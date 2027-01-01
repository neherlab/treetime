use crate::commands::shared::dates_input::read_date_rows;
use crate::commands::shared::leaf_order::leaf_order;
use crate::commands::shared::model::check_final_partition_rates;
use crate::commands::shared::sequence_inputs::{
  AlignmentSource, InputTree, SequenceSources, TreeSource, read_tree_and_records,
};
use crate::commands::timetree::args::{TreetimeTimetreeArgs, check_branch_length_settings};
use crate::commands::timetree::branch_length_mode::{ResolvedBranchLengthMode, resolve_branch_length_mode};
use eyre::Report;
use std::path::Path;
use treetime::build::build_tree::TreeBuildProvenance;
use treetime::cancel::Cancel;
use treetime::partition::resolve::PartitionPlan;
use treetime::partition::share::ShareGroup;
use treetime::progress::{LogSink, StageSink};
use treetime_graph::graph::Graph;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::node::GraphNodeKey;
use treetime_graph::node_names::NodeNames;
use treetime_io::dates_csv::DateConstraint;

pub(crate) fn load_input_data(
  args: &TreetimeTimetreeArgs,
  seed: u64,
  inferred_tree: Option<&Path>,
  cancel: &dyn Cancel,
  stages: &dyn StageSink,
  log: &dyn LogSink,
) -> Result<InputData, Report> {
  let date_rows = read_date_rows(&args.dates)?;
  let InputTree {
    tree: nwk_parsed,
    records,
    tree_build,
    partitions: built_partitions,
  } = read_tree_and_records(
    &TreeSource {
      input: &args.tree_input,
      newick_dialect: args.newick_dialect,
      seed,
      inferred_tree,
    },
    &args.sequences,
    &args.sequence_model.model,
    cancel,
    stages,
    log,
  )?;
  let names = nwk_parsed.names;
  let graph = nwk_parsed.graph;
  let branch_lengths = nwk_parsed.branch_lengths;
  let input_leaf_order = leaf_order(&graph);
  let has_alignment = !args.sequences.alignments.is_empty();
  let branch_length_mode = resolve_branch_length_mode(args.branch_lengths.mode, has_alignment, &branch_lengths, log);
  check_branch_length_settings(&args.marginal_only_settings, &branch_length_mode)?;

  let SequenceSources {
    alignments: sequences,
    partitions,
    share_groups,
  } = args.sequences.read_partitions(
    records,
    built_partitions,
    &args.sequence_model.model,
    &graph,
    &names,
    log,
  )?;
  check_final_partition_rates(args.sequence_model.partition_rates_given, partitions.len())?;

  let dates = date_rows.pair(&graph, &names, log);

  Ok(InputData {
    tree_build,
    graph,
    names,
    branch_lengths,
    branch_length_mode,
    input_leaf_order,
    sequences,
    partitions,
    share_groups,
    dates,
  })
}

pub(crate) struct InputData {
  pub tree_build: Option<TreeBuildProvenance>,
  pub graph: Graph,
  pub names: NodeNames,
  pub branch_lengths: EdgeMap<Option<f64>>,
  pub branch_length_mode: ResolvedBranchLengthMode,
  pub input_leaf_order: Vec<GraphNodeKey>,
  pub sequences: Vec<AlignmentSource>,
  pub partitions: Vec<PartitionPlan>,
  pub share_groups: Vec<ShareGroup>,
  pub dates: NodeMap<DateConstraint>,
}
