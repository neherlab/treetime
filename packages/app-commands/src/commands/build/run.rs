use crate::commands::build::args::TreetimeBuildArgs;
use crate::commands::shared::build_alignment::{BuildAlignment, read_build_alignment, stream_build_alignment};
use crate::commands::shared::partition::resolve_items;
use crate::commands::shared::partition_output::write_partition_layout_output;
use crate::commands::shared::seed::SeedArgs;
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
use treetime::partition::resolve::{PartitionLayout, PartitionOrigin, PartitionPlan, RunDefaults};
use treetime::partition::share::default_share_groups;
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
  let BuiltTree {
    tree,
    samples,
    partitions,
    ..
  } = if let [path] = args.alignments.as_slice() {
    stream_build_alignment(path, &alphabet, args.gap_fill, log, |records| {
      let resolve_partitions = |length: usize| -> Result<Option<Vec<PartitionPlan>>, Report> {
        if has_rules || wants_hyper {
          let run = RunDefaults {
            model: GtrModel::Infer,
            alphabet: Some(args.alphabet),
          };
          return Ok(Some(resolve_items(&args.items, &[length], &run, log)?));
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
    })?
    .built
  } else {
    let BuildAlignment { names, seqs } = read_build_alignment(&args.alignments, &alphabet, args.gap_fill, log)?;
    build_tree(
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
    .map_err(OperationError::into_report)?
  };

  cancel.check()?;
  stages.report("Writing output", 1.0, "");
  let exported_partitions = partitions.unwrap_or_else(|| {
    let length = samples.as_ref().map_or(0, |samples| samples.length());
    args
      .items
      .iter()
      .map(|item| PartitionPlan {
        layout: PartitionLayout {
          number: item.label.number,
          name: item.label.name.clone(),
          alignment: item.label.number,
          columns: (0..length).collect(),
          origin: PartitionOrigin {
            alignment_name: item.label.name.clone(),
            ..PartitionOrigin::default()
          },
        },
        model: GtrModel::Infer,
      })
      .collect()
  });
  let share_groups = default_share_groups(&exported_partitions);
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
