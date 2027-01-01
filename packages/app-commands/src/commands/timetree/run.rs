use crate::commands::shared::gtr_output::{partition_models, write_gtr_output};
use crate::commands::shared::partition_output::write_partition_layout_output;
use crate::commands::shared::reconstructed_fasta::NucFastaWriters;
use crate::commands::shared::seed::SeedArgs;
use crate::commands::shared::tree_builder::BUILD_TREE_RANDOM_STEP;
use crate::commands::timetree::args::TreetimeTimetreeArgs;
use crate::commands::timetree::branch_length_mode::settle_branch_length_outputs;
use crate::commands::timetree::initialization::load_input_data;
use crate::commands::timetree::segments::run_segment_timetree_command;
use crate::commands::timetree::trace::TimetreeTraceSink;
use app_output::annotated_graph::{AnnotatedGraph, Divergence, TreeDates, TreeSequences};
use app_output::augur_node_data_refine::{RefineRun, total_mutation_counts, write_augur_node_data_refine};
use app_output::command_outputs::CommandKind;
use app_output::dates_table::write_dates_table_file;
use app_output::mutation_filter::UnknownMutationFilter;
use app_output::output_format::FileFormat;
use app_output::output_plan::{OutputSelection, ResolvedOutputs, TreeWriteKind, output_unavailable};
use app_output::table_output::table_write_file;
use app_output::tree_output::{write_run_tree_outputs, write_tree_outputs_per_alignment};
use eyre::Report;
use itertools::Itertools;
use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;
use treetime::alphabet::alphabet::Alphabet;
use treetime::build::build_tree::TreeBuildProvenance;
use treetime::cancel::Cancel;
use treetime::clock::divergence::root_to_node_divergences;
use treetime::clock::prune_tips::PruneTips;
use treetime::gtr::get_gtr::{BranchLengthUnit, ClockOutput};
use treetime::make_internal_error;
use treetime::partition::marginal::posterior_states::AmbiguityThreshold;
use treetime::partition::result::AlignmentSequences;
use treetime::partition::share::ShareGroup;
use treetime::partition::split::SequenceInput;
use treetime::progress::{LogSink, StageSink};
use treetime::progress_info;
use treetime::reroot::params::RerootSpec;
use treetime::seq::mutation::Mutation;
use treetime::seq::sink::{SeqItem, SeqSink, SeqTrack};
use treetime::timetree::coalescent::CoalescentOutput;
use treetime::timetree::confidence::NodeConfidenceInterval;
use treetime::timetree::params::{BranchLengthMode, TimetreeParams};
use treetime::timetree::pipeline::{self, SequenceLength, TimetreeInput, TimetreeOutput, TimetreeSequences};
use treetime_graph::graph::Graph;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::node::GraphNodeKey;
use treetime_graph::node_names::NodeNames;
use treetime_io::dates_csv::DateConstraint;
use treetime_primitives::Seq;
use treetime_utils::cast::ToF64Exact;
use treetime_utils::io::json::{JsonPretty, json_write_file};

pub fn run_timetree_estimation(
  args: &TreetimeTimetreeArgs,
  cancel: &dyn Cancel,
  stages: &dyn StageSink,
  log: &dyn LogSink,
) -> Result<(), Report> {
  cancel.check()?;
  if args.tree_input.is_segments() {
    return run_segment_timetree_command(args, cancel, stages, log);
  }
  stages.report("Loading input", 0.0, "");

  let mut resolved = args.outputs.resolve()?;
  let ambiguity = &args.ambiguity_outputs;
  ambiguity.warn_unwritten(&resolved, log);

  let random_steps = [
    args.tree_input.is_build().then_some(BUILD_TREE_RANDOM_STEP),
    (!args.dating.keep_polytomies).then_some("polytomy resolution"),
  ]
  .into_iter()
  .flatten()
  .collect_vec();
  let seed = SeedArgs::resolve(args.seed, &random_steps, log);
  let input_data = load_input_data(
    args,
    seed,
    resolved.path(OutputSelection::InferredTreeNwk),
    cancel,
    stages,
    log,
  )?;
  let tree_build = input_data.tree_build.clone();
  let share_groups = input_data.share_groups.clone();
  let exported_partitions = resolved
    .path(OutputSelection::Partitions)
    .is_some()
    .then(|| input_data.partitions.clone());
  let input_leaf_order = input_data.input_leaf_order.clone();
  let branch_length_mode = input_data.branch_length_mode.mode;
  let (sources, aln_descs): (Vec<_>, BTreeMap<_, _>) = input_data
    .sequences
    .into_iter()
    .enumerate()
    .map(|(index, aligned)| (aligned.source, (index + 1, aligned.descs)))
    .unzip();
  let sequences = if sources.is_empty() {
    TimetreeSequences::Length(SequenceLength {
      length: args.branch_lengths.sequence_length,
      model: args.sequence_model.model.clone(),
      alphabet: args.sequences.alphabet,
    })
  } else {
    TimetreeSequences::Alignments(SequenceInput {
      alignments: sources,
      partitions: input_data.partitions,
      share_groups: input_data.share_groups,
    })
  };
  settle_branch_length_outputs(&mut resolved, &input_data.branch_length_mode, log)?;
  let reconstructed_nuc_fasta = resolved.alignment_paths(OutputSelection::Sequences);
  let mutation_units = args.branch_lengths.mutation_units;
  if mutation_units {
    input_data
      .branch_length_mode
      .require_marginal(&["divergence_units"], "--divergence-units mutations")?;
  }
  let sequence_outputs_requested =
    sequence_outputs_requested(&resolved, mutation_units, !reconstructed_nuc_fasta.is_empty());
  let mut trace_sink = TimetreeTraceSink::new(resolved.path(OutputSelection::Tracelog), stages)?;
  let reroot_spec = args
    .reroot
    .as_ref()
    .map(|reroot| reroot.spec(&input_data.graph, &input_data.names))
    .transpose()?;
  let prune_tips = args
    .clock
    .prune_tips
    .resolve(&input_data.graph, &input_data.names, log)?;
  let params = timetree_params(
    args,
    branch_length_mode,
    reroot_spec,
    prune_tips,
    sequence_outputs_requested,
    seed,
  );

  let input = TimetreeInput {
    graph: input_data.graph,
    names: input_data.names,
    sequences,
    dates: Some(input_data.dates),
    branch_lengths: input_data.branch_lengths,
  };

  let mut recon_sink = (!reconstructed_nuc_fasta.is_empty())
    .then(|| {
      Ok::<_, Report>(ReconstructedNucSink {
        writers: NucFastaWriters::create(reconstructed_nuc_fasta, aln_descs)?,
        ambiguity: ambiguity.threshold_for(OutputSelection::Sequences),
      })
    })
    .transpose()?;

  let output = pipeline::run(
    &params,
    input,
    Some(&mut trace_sink),
    recon_sink.as_mut().map(|sink| -> &mut dyn SeqSink { sink }),
    cancel,
    stages,
    log,
  )
  .map_err(|err| err.into_report())?;
  trace_sink.finish()?;
  if let Some(sink) = recon_sink {
    for path in sink.writers.finish()? {
      progress_info!(
        log,
        "Wrote reconstructed nucleotide FASTA to {path}",
        path = path.display()
      );
    }
  }

  stages.report("Writing output", 0.95, "");
  progress_info!(log, "### TreeTime: writing outputs");
  let clock = ClockOutput {
    rate: output.clock_model.clock_rate(),
    relaxed: !args.clock.relax.is_empty(),
  };
  write_model_outputs(&resolved, &output, &share_groups, clock, log)?;
  if let Some(exported_partitions) = &exported_partitions {
    write_partition_layout_output(
      &resolved,
      &args.sequences.alignments,
      exported_partitions,
      &share_groups,
      log,
    )?;
  }
  let tree_inputs = TreeOutputInputs {
    input_leaf_order,
    report_ambiguous: args.tip_sequences.report_ambiguous,
    mutation_units,
    tree_build,
  };
  write_result_outputs(args, &resolved, output, tree_inputs, log)?;

  stages.report("Done", 1.0, "");
  Ok(())
}

fn timetree_params(
  args: &TreetimeTimetreeArgs,
  branch_length_mode: BranchLengthMode,
  reroot_spec: Option<RerootSpec>,
  prune_tips: PruneTips,
  sequence_outputs_requested: bool,
  seed: u64,
) -> TimetreeParams {
  TimetreeParams {
    dense: args.sequence_model.dense,
    branch_length_mode,
    indel_policy: args.branch_lengths.indel_policy,
    partition_rates: args.sequence_model.partition_rates,
    clock_rate: args.clock.clock_rate,
    clock_std_dev: args.clock.clock_std_dev,
    reroot_spec,
    allow_negative_rate: args.clock.allow_negative_rate,
    clock_filter: args.clock.clock_filter,
    prune_tips,
    max_iter: args.dating.max_iter,
    resolve_polytomies: !args.dating.keep_polytomies,
    relax: args.clock.relax.clone(),
    coalescent: args.dating.coalescent.mode,
    n_skyline: args.dating.coalescent.n_skyline,
    skyline_stiffness: args.dating.coalescent.skyline_stiffness,
    coalescent_confidence: args.dating.coalescent.confidence,
    gen_per_year: args.dating.coalescent.gen_per_year,
    confidence: args.dating.confidence,
    include_leaves: args.tip_sequences.include_leaves,
    report_ambiguous: args.tip_sequences.report_ambiguous,
    impute_missing_data: args.tip_sequences.impute_missing_data,
    sequence_outputs_requested,
    seed,
    max_grid_points: args.dating.max_grid_points,
    collapse_short_branches: args.dating.collapse_short_branches,
  }
}

fn write_model_outputs(
  resolved: &ResolvedOutputs,
  output: &TimetreeOutput,
  share_groups: &[ShareGroup],
  clock: ClockOutput,
  log: &dyn LogSink,
) -> Result<(), Report> {
  for selection in [OutputSelection::Coalescent, OutputSelection::CoalescentJson] {
    let Some(file) = resolved.non_tree_outputs.get(&selection) else {
      continue;
    };
    match output.coalescent.as_ref() {
      Some(coalescent) => {
        write_coalescent(selection, coalescent, &file.path)?;
        progress_info!(log, "Wrote coalescent output to {}", file.path.display());
      },
      None => output_unavailable(selection, file, "no coalescent prior was set (use --coalescent)", log)?,
    }
  }

  if let Some(path) = resolved.path(OutputSelection::ClockModel) {
    json_write_file(path, &output.clock_model, JsonPretty(true))?;
  }
  if let Some(path) = resolved.path(OutputSelection::Rtt) {
    table_write_file(path, &output.clock_regression)?;
  }

  write_gtr_output(
    resolved,
    &partition_models(
      &output.partitions,
      &output.alignments,
      BranchLengthUnit::SubstitutionsPerSite,
      Some(clock),
      share_groups,
    )?,
    "the run has no alignment (provide --alignment)",
    log,
  )
}

fn write_coalescent(selection: OutputSelection, coalescent: &CoalescentOutput, path: &Path) -> Result<(), Report> {
  match selection.file_format() {
    FileFormat::Table => table_write_file(path, coalescent.rows()),
    FileFormat::Chart | FileFormat::Single => json_write_file(path, coalescent, JsonPretty(true)),
  }
}

fn write_result_outputs(
  args: &TreetimeTimetreeArgs,
  resolved: &ResolvedOutputs,
  output: TimetreeOutput,
  inputs: TreeOutputInputs,
  log: &dyn LogSink,
) -> Result<(), Report> {
  let TimetreeOutput {
    mut graph,
    names,
    node_dates,
    divergences,
    outliers,
    bad_branches,
    branch_lengths,
    date_branch_lengths,
    clock_model,
    confidence_intervals,
    dates,
    alignments: mut results,
    ..
  } = output;
  let maps = results
    .iter_mut()
    .filter_map(|result| {
      let sequences = result.sequences.take()?;
      Some(
        timetree_output_maps(&graph, sequences, inputs.report_ambiguous, &result.alphabet)
          .map(|maps| (result.number, maps)),
      )
    })
    .collect::<Result<BTreeMap<_, _>, Report>>()?;
  if inputs.mutation_units && maps.is_empty() {
    return make_internal_error!("Mutation divergence units were requested, but no ancestral reconstruction ran");
  }
  let mutation_counts = inputs
    .mutation_units
    .then(|| total_mutation_counts(maps.values().map(|maps| &maps.edge_mutation_counts)));

  let topology_order =
    args
      .topology_order
      .resolve(&graph, &names, Some(inputs.input_leaf_order), args.newick_dialect)?;
  topology_order.apply(&mut graph, &names, &branch_lengths)?;

  let sequences = results
    .iter()
    .filter_map(|result| {
      let maps = maps.get(&result.number)?;
      let sequences = TreeSequences {
        alphabet: &result.alphabet,
        root_sequence: &maps.root_sequence,
        edge_mutations: &maps.edge_mutations,
        amino_acids: None,
        comment_positions: args.positions,
      };
      Some((result.number, sequences))
    })
    .collect();
  let trees = TimetreeTrees {
    graph: &graph,
    names: &names,
    branch_lengths: &branch_lengths,
    date_branch_lengths: &date_branch_lengths,
    divergences: &divergences,
    sequences: &sequences,
    mutation_counts: mutation_counts.as_ref(),
    node_dates: &node_dates,
    confidence_intervals: confidence_intervals.as_deref(),
    outliers: &outliers,
    bad_branches: &bad_branches,
    input_dates: dates.as_ref(),
  };
  let run = RefineRun {
    alignments: &args.sequences.alignments,
    mutation_counts: mutation_counts.as_ref(),
    input_tree: args.tree_input.tree(),
    clock_model: Some(&clock_model),
    tree_build: inputs.tree_build.as_ref(),
  };
  write_timetree_trees(&trees, &run, resolved, log)
}

struct TreeOutputInputs {
  input_leaf_order: Vec<GraphNodeKey>,
  report_ambiguous: bool,
  mutation_units: bool,
  tree_build: Option<TreeBuildProvenance>,
}

fn write_timetree_trees(
  trees: &TimetreeTrees<'_>,
  run: &RefineRun<'_>,
  resolved: &ResolvedOutputs,
  log: &dyn LogSink,
) -> Result<(), Report> {
  let mutation_divergences = trees
    .mutation_counts
    .map(|counts| mutation_divergences(trees.graph, counts))
    .transpose()?;
  let date_confidence: Option<NodeMap<[f64; 2]>> = trees.confidence_intervals.map(|intervals| {
    intervals
      .iter()
      .map(|interval| (interval.key, [interval.lower, interval.upper]))
      .collect()
  });
  let excluded: BTreeSet<GraphNodeKey> = trees
    .graph
    .get_nodes()
    .map(|node| node.key())
    .filter(|key| trees.outliers.contains(key) || trees.bad_branches[key])
    .collect();
  let annotated = AnnotatedGraph {
    graph: trees.graph,
    names: trees.names,
    divergence_branch_lengths: trees.branch_lengths,
    time_branch_lengths: Some(trees.date_branch_lengths),
    divergence: Divergence::Values(mutation_divergences.as_ref().unwrap_or(trees.divergences)),
    sequences: None,
    dates: Some(TreeDates {
      num_date: trees.node_dates,
      confidence: date_confidence.as_ref(),
      excluded: &excluded,
      input_dates: trees.input_dates,
    }),
    traits: None,
  };
  let tree = write_run_tree_outputs(&annotated, resolved, CommandKind::Timetree, log)?;
  if let (Some(tree), Some(path)) = (&tree, resolved.path(OutputSelection::Dates)) {
    write_dates_table_file(tree, path)?;
    progress_info!(log, "Wrote node dates to {path}", path = path.display());
  }
  if let (Some(tree), Some(path)) = (&tree, resolved.path(OutputSelection::NodeData)) {
    write_augur_node_data_refine(tree, run, path)?;
    progress_info!(log, "Wrote augur node data JSON to {path}", path = path.display());
  }
  write_tree_outputs_per_alignment(&annotated, trees.sequences, None, resolved, CommandKind::Timetree, log)
}

struct TimetreeTrees<'a> {
  graph: &'a Graph,
  names: &'a NodeNames,
  branch_lengths: &'a EdgeMap<Option<f64>>,
  date_branch_lengths: &'a EdgeMap<Option<f64>>,
  divergences: &'a NodeMap<f64>,
  sequences: &'a BTreeMap<usize, TreeSequences<'a>>,
  mutation_counts: Option<&'a EdgeMap<usize>>,
  node_dates: &'a NodeMap<Option<f64>>,
  confidence_intervals: Option<&'a [NodeConfidenceInterval]>,
  outliers: &'a BTreeSet<GraphNodeKey>,
  bad_branches: &'a NodeMap<bool>,
  input_dates: Option<&'a NodeMap<DateConstraint>>,
}

fn mutation_divergences(graph: &Graph, mutation_counts: &EdgeMap<usize>) -> Result<NodeMap<f64>, Report> {
  root_to_node_divergences(graph, |edge_key| {
    mutation_counts
      .get(edge_key)
      .copied()
      .unwrap_or_default()
      .to_f64_exact()
  })
}

struct ReconstructedNucSink {
  writers: NucFastaWriters,
  ambiguity: Option<AmbiguityThreshold>,
}

impl SeqSink for ReconstructedNucSink {
  fn needs_unemitted(&self, _track: SeqTrack<'_>) -> bool {
    false
  }

  fn emit(&mut self, item: SeqItem<'_>) -> Result<(), Report> {
    match item.track {
      SeqTrack::Nuc(_) if !item.emitted => Ok(()),
      SeqTrack::Nuc(alignment) => self
        .writers
        .write(alignment, item.key, item.name, &item.seq_with_ambiguity()),
      SeqTrack::Aa(cds) => {
        make_internal_error!("Timetree reconstructed-nucleotide FASTA sink received an amino-acid track '{cds}'")
      },
    }
  }

  fn ambiguity(&self) -> Option<AmbiguityThreshold> {
    self.ambiguity
  }
}

fn timetree_output_maps(
  graph: &Graph,
  sequences: AlignmentSequences,
  report_ambiguous: bool,
  alphabet: &Alphabet,
) -> Result<TimetreeOutputMaps, Report> {
  let AlignmentSequences {
    root_sequence,
    edge_mutations,
    edge_mutation_counts,
  } = sequences;
  Ok(TimetreeOutputMaps {
    root_sequence,
    edge_mutations: UnknownMutationFilter::new(alphabet.unknown(), report_ambiguous)
      .reported_edge_mutations(graph, edge_mutations)?,
    edge_mutation_counts,
  })
}

fn sequence_outputs_requested(resolved: &ResolvedOutputs, mutation_units: bool, writes_fasta: bool) -> bool {
  mutation_units
    || writes_fasta
    || resolved
      .tree_write_kinds()
      .any(|kind| !matches!(kind, TreeWriteKind::GraphJson | TreeWriteKind::Dot))
}

struct TimetreeOutputMaps {
  root_sequence: Seq,
  edge_mutations: EdgeMap<Vec<Mutation>>,
  edge_mutation_counts: EdgeMap<usize>,
}
