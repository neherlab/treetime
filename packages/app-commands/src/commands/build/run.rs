use crate::commands::build::args::TreetimeBuildArgs;
use crate::commands::shared::build_alignment::{
  BuildAlignment, StreamedBuild, read_build_alignment, stream_build_alignment,
};
use crate::commands::shared::partition::resolve_items;
use crate::commands::shared::partition_output::write_partition_layout_output;
use crate::commands::shared::seed::SeedArgs;
use crate::commands::shared::share_groups::share_argument_error;
use crate::commands::shared::tree_builder::BUILD_TREE_RANDOM_STEP;
use app_output::annotated_graph::{AnnotatedGraph, Divergence};
use app_output::command_outputs::CommandKind;
use app_output::tree_output::write_run_tree_outputs;
use eyre::Report;
use treetime::alphabet::alphabet::Alphabet;
use treetime::build::build_tree::{BuiltTree, TreeBuildRequest, build_tree, build_tree_streamed_with_partitions};
use treetime::build::method::MethodArgs;
use treetime::cancel::Cancel;
use treetime::error::OperationError;
use treetime::gtr::get_gtr::GtrModel;
use treetime::partition::resolve::{PartitionPlan, RunDefaults};
use treetime::partition::share::share_groups;
use treetime::progress::{LogSink, StageSink};
use treetime_io::nwk::NwkParse;

pub fn run_build(
  args: &TreetimeBuildArgs,
  cancel: &dyn Cancel,
  stages: &dyn StageSink,
  log: &dyn LogSink,
) -> Result<(), Report> {
  let resolved = args.outputs.resolve()?;

  cancel.check()?;
  stages.report("Reading input", 0.0, "");
  let alphabet = Alphabet::new(args.alphabet)?;
  let seed = SeedArgs::resolve(args.seed, &[BUILD_TREE_RANDOM_STEP], log);
  let wants_hyper = matches!(
    &args.method,
    MethodArgs::NativeParsimony(params) if params.hypervariable_partition == Some(true)
  );
  let has_rules = args.items.iter().any(|item| item.rules.is_some());
  let run_defaults = RunDefaults {
    model: GtrModel::Infer,
    alphabet: Some(args.alphabet),
  };
  let (tree, exported_partitions) = if let [path] = args.alignments.as_slice() {
    let StreamedBuild {
      built: BuiltTree {
        tree,
        samples,
        partitions,
        ..
      },
      length,
      ..
    } = stream_build_alignment(path, &alphabet, args.gap_fill, log, |records| {
      let resolve_partitions = |len: usize| -> Result<Option<Vec<PartitionPlan>>, Report> {
        if has_rules || wants_hyper {
          return Ok(Some(resolve_items(&args.items, &[len], &run_defaults, log)?));
        }
        Ok(None)
      };
      build_tree_streamed_with_partitions(
        records,
        &alphabet,
        &args.method,
        seed,
        resolve_partitions,
        cancel,
        stages,
        log,
      )
      .map_err(OperationError::into_report)
    })?;
    let exported = if let Some(plans) = partitions {
      plans
    } else {
      let len = samples.as_ref().map(|samples| samples.length()).or(length).unwrap_or(0);
      resolve_items(&args.items, &[len], &run_defaults, log)?
    };
    (tree, exported)
  } else {
    let BuildAlignment { names, seqs, lengths } =
      read_build_alignment(&args.alignments, &alphabet, args.gap_fill, log)?;
    let BuiltTree { tree, .. } = build_tree(
      TreeBuildRequest {
        names: &names,
        seqs: &seqs,
        alphabet: &alphabet,
        method: args.method.clone(),
        seed,
      },
      cancel,
      stages,
      log,
    )
    .map_err(OperationError::into_report)?;
    let exported = resolve_items(&args.items, &lengths, &run_defaults, log)?;
    (tree, exported)
  };

  let share_groups = share_groups(&args.site_model.shared_params, &exported_partitions).map_err(share_argument_error)?;

  cancel.check()?;
  stages.report("Writing output", 1.0, "");
  write_partition_layout_output(&resolved, &args.alignments, &exported_partitions, &share_groups, log)?;
  let NwkParse {
    graph,
    names,
    branch_lengths,
    ..
  } = tree;
  let annotated = AnnotatedGraph {
    graph: &graph,
    names: &names,
    divergence_branch_lengths: &branch_lengths,
    time_branch_lengths: None,
    divergence: Divergence::CumulativeBranchLength,
    sequences: None,
    dates: None,
    traits: None,
  };
  write_run_tree_outputs(&annotated, &resolved, CommandKind::Build, log)?;
  stages.report("Done", 1.0, "");
  Ok(())
}
