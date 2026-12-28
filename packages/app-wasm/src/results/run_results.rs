use crate::command::{OutputAlignment, OutputFile};
use crate::results::auspice::{AuspiceDocument, display_auspice};
use crate::results::citation::{Citation, citation};
use crate::results::clock::{ClockResults, clock_results};
use crate::results::models::{RunModels, run_models};
use crate::results::mutations::{AncestralResults, ancestral_results};
use crate::results::outputs::{FinishedRun, OutputProblem, RunFiles, RunOutputs, run_files, shown_auspice};
use crate::results::timetree::{TimetreeOutputs, TimetreeResults, timetree_results};
use crate::results::tree::ResultTree;
use app_commands::command_config::CommandConfig;
use deser::Serialize;
use eyre::Report;
use schemars::JsonSchema;
use treetime::alphabet::alphabet::Alphabet;
use treetime_io::auspice_types::AuspiceTree;
use treetime_schema::skip_serializing_optionals;
use treetime_utils::make_internal_error;
use util_augur_node_data_json::AugurNodeDataJsonRefine;

pub fn run_results(run: &FinishedRun) -> Result<RunResults, Report> {
  read_run(run).map(|read| read.results)
}

pub fn run_view(run: &FinishedRun) -> Result<RunView, Report> {
  let ReadRun { results, auspice } = read_run(run)?;
  Ok(RunView {
    results,
    auspice: auspice.map(display_auspice).transpose()?,
  })
}

/// Results of a finished run and its tree as the app shows it, from one read of its output files.
#[derive(Clone, Debug, JsonSchema, Serialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
pub struct RunView {
  /// Results read from the output files.
  pub results: RunResults,
  /// Auspice file of the run with the color scales that the app shows; absent when the run wrote none.
  pub auspice: Option<AuspiceDocument>,
}

pub fn read_run(run: &FinishedRun) -> Result<ReadRun, Report> {
  let RunFiles { config, output_files } = run_files(run)?;
  let RunOutputs {
    auspice,
    tree,
    clock_model,
    clock_rows,
    node_data,
    gtr,
    trace,
    coalescent,
    problems,
  } = RunOutputs::read(run.command, &run.folder, &output_files);
  let results = match &config {
    CommandConfig::Timetree { config } => CommandResults::Timetree(Box::new(timetree_results(
      &TimetreeOutputs {
        tree: tree.as_ref(),
        clock_model: clock_model.as_ref(),
        clock_rows: clock_rows.as_deref(),
        node_data_clock: node_data.as_ref().and_then(|data| data.metadata.clock.as_ref()),
        trace: trace.as_deref().unwrap_or_default(),
        coalescent: coalescent.as_deref().unwrap_or_default(),
      },
      config,
    ))),
    CommandConfig::Clock { .. } => CommandResults::Clock(clock_results(
      tree.as_ref(),
      clock_model.as_ref(),
      clock_rows.as_deref(),
    )),
    CommandConfig::Ancestral { config } => CommandResults::Ancestral(ancestral_results(
      tree.as_ref(),
      &Alphabet::new(config.alphabet_args.alphabet_name().unwrap_or_default())?,
    )?),
    CommandConfig::Optimize { .. } => CommandResults::Optimize(tree_summary(tree.as_ref(), node_data.as_ref())),
    CommandConfig::Prune { .. } => CommandResults::Prune(tree_summary(tree.as_ref(), None)),
    CommandConfig::Build { .. } => CommandResults::Build(tree_summary(tree.as_ref(), None)),
    CommandConfig::Homoplasy { .. } | CommandConfig::Mugration { .. } => {
      return make_internal_error!("a `{}` run has the configuration of another command", run.command);
    },
  };
  Ok(ReadRun {
    results: RunResults {
      tree,
      tree_alignment: tree_alignment(&output_files),
      models: run_models(gtr.as_ref()),
      results,
      citation: citation(),
      problems,
    },
    auspice,
  })
}

pub struct ReadRun {
  pub results: RunResults,
  pub auspice: Option<AuspiceTree>,
}

/// Results of a finished run, read from its output files.
#[derive(Clone, Debug, PartialEq, JsonSchema, Serialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
pub struct RunResults {
  /// Tree of the run's Auspice file; absent when the run wrote none.
  pub tree: Option<ResultTree>,
  /// Alignment file whose Auspice file gives the tree, when the run has several alignment files.
  pub tree_alignment: Option<OutputAlignment>,
  /// Substitution models and alignment files of the run's model document; empty when the run wrote none.
  pub models: RunModels,
  /// Results specific to the command of the run.
  pub results: CommandResults,
  /// The publication to cite.
  pub citation: Citation,
  /// Output files that could not be read.
  pub problems: Vec<OutputProblem>,
}

/// Results specific to the command of a run.
#[derive(Clone, Debug, PartialEq, JsonSchema, Serialize)]
#[schemars(tag = "command", content = "data", rename_all = "kebab-case")]
#[deser(tag = "command", content = "data", rename_all = "kebab-case")]
pub enum CommandResults {
  Timetree(Box<TimetreeResults>),
  Clock(ClockResults),
  Ancestral(AncestralResults),
  Optimize(TreeSummary),
  Prune(TreeSummary),
  Build(TreeSummary),
}

fn tree_alignment(output_files: &[OutputFile]) -> Option<OutputAlignment> {
  let several = output_files
    .iter()
    .any(|file| file.alignment.as_ref().is_some_and(|alignment| alignment.number > 1));
  shown_auspice(output_files)
    .filter(|_| several)
    .and_then(|file| file.alignment.clone())
}

fn tree_summary(tree: Option<&ResultTree>, node_data: Option<&AugurNodeDataJsonRefine>) -> TreeSummary {
  let samples = tree.map_or(0, |tree| tree.tips().count());
  TreeSummary {
    samples,
    internal_nodes: tree.map_or(0, |tree| tree.nodes.len() - samples),
    mutations: tree.map_or(0, |tree| tree.nodes.iter().map(|node| node.mutations.len()).sum()),
    total_branch_length: node_data
      .filter(|data| !data.nodes.is_empty())
      .map(|data| data.nodes.values().map(|node| node.branch_length).sum()),
  }
}

/// Summary of a tree an `optimize` or `prune` run wrote.
#[derive(Clone, Debug, PartialEq, JsonSchema, Serialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
pub struct TreeSummary {
  /// Number of samples.
  pub samples: usize,
  /// Number of internal nodes.
  pub internal_nodes: usize,
  /// Number of nucleotide mutations on all branches.
  pub mutations: usize,
  /// Sum of the branch lengths in the node data file.
  pub total_branch_length: Option<f64>,
}
