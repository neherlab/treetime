use crate::annotated_graph::{AnnotatedGraph, AnnotatedTreeView, TreeSequences};
use crate::auspice::auspice_tree;
use crate::branch_length_digits::BranchLengthDigits;
use crate::command_outputs::CommandKind;
use crate::nwk_comments::nwk_node_comments;
use crate::output_plan::{ResolvedOutputs, TreeWriteKind};
use crate::usher_mat::mat_tree;
use chrono::Utc;
use eyre::{Report, WrapErr};
use itertools::Itertools;
use std::collections::BTreeMap;
use std::path::PathBuf;
use treetime::progress::LogSink;
use treetime::progress_warn;
use treetime_graph::graph::Graph;
use treetime_io::graphviz::graphviz_write_file;
use treetime_io::nex::nex_write_file;
use treetime_io::nwk::{NwkNodeComments, NwkStyle, NwkWriteOptions, nwk_write_file};
use treetime_io::usher_mat::usher_mat_pb_write_file;
use treetime_utils::io::json::{JsonPretty, json_write_file};
use treetime_utils::make_internal_report;

pub fn write_run_tree_outputs<'a>(
  graph: &'a AnnotatedGraph<'a>,
  resolved: &ResolvedOutputs,
  command: CommandKind,
  log: &dyn LogSink,
) -> Result<Option<AnnotatedTreeView<'a>>, Report> {
  write_tree_output_set(graph, &resolved.tree_outputs, resolved, command, log)
}

pub fn write_tree_outputs_per_alignment<'a>(
  run_graph: &AnnotatedGraph<'a>,
  sequences: &BTreeMap<usize, TreeSequences<'a>>,
  segment_graphs: Option<&BTreeMap<usize, Graph>>,
  resolved: &ResolvedOutputs,
  command: CommandKind,
  log: &dyn LogSink,
) -> Result<(), Report> {
  for alignment in resolved.alignments() {
    let topology = match segment_graphs {
      None => run_graph.graph,
      Some(graphs) => graphs
        .get(&alignment)
        .ok_or_else(|| make_internal_report!("Alignment {alignment} has no segment graph"))?,
    };
    let graph = AnnotatedGraph {
      graph: topology,
      sequences: sequences.get(&alignment).copied(),
      ..*run_graph
    };
    write_alignment_tree_outputs(&graph, alignment, resolved, command, log)?;
  }
  Ok(())
}

pub fn write_alignment_tree_outputs<'a>(
  graph: &'a AnnotatedGraph<'a>,
  alignment: usize,
  resolved: &ResolvedOutputs,
  command: CommandKind,
  log: &dyn LogSink,
) -> Result<Option<AnnotatedTreeView<'a>>, Report> {
  let outputs = resolved.alignment_tree_outputs(alignment);
  write_tree_output_set(graph, &outputs, resolved, command, log)
}

fn write_tree_output_set<'a>(
  graph: &'a AnnotatedGraph<'a>,
  outputs: &BTreeMap<TreeWriteKind, PathBuf>,
  resolved: &ResolvedOutputs,
  command: CommandKind,
  log: &dyn LogSink,
) -> Result<Option<AnnotatedTreeView<'a>>, Report> {
  write_graph_outputs(graph, outputs)?;
  let tree = tree_view_for_outputs(graph, resolved)?;
  if let Some(tree) = &tree {
    write_tree_outputs(tree, outputs, resolved.branch_length_digits, command, log)?;
  }
  Ok(tree)
}

pub fn write_graph_outputs(
  graph: &AnnotatedGraph<'_>,
  outputs: &BTreeMap<TreeWriteKind, PathBuf>,
) -> Result<(), Report> {
  for (kind, path) in outputs {
    match kind {
      TreeWriteKind::GraphJson => json_write_file(path, graph.graph, JsonPretty(false))?,
      TreeWriteKind::Dot => graphviz_write_file(path, graph.graph, graph.names, graph.divergence_branch_lengths)?,
      TreeWriteKind::Nwk(_)
      | TreeWriteKind::Nexus
      | TreeWriteKind::DivergenceNwk(_)
      | TreeWriteKind::DivergenceNexus
      | TreeWriteKind::Auspice
      | TreeWriteKind::MatPb
      | TreeWriteKind::MatJson => {},
    }
  }
  Ok(())
}

pub fn tree_view_for_outputs<'a>(
  graph: &'a AnnotatedGraph<'a>,
  outputs: &ResolvedOutputs,
) -> Result<Option<AnnotatedTreeView<'a>>, Report> {
  let paths = outputs.tree_based_paths();
  if paths.is_empty() {
    return Ok(None);
  }
  AnnotatedTreeView::new(graph).map(Some).wrap_err_with(|| {
    format!(
      "These outputs need a tree and were not written: {}",
      paths.iter().map(|path| format!("'{}'", path.display())).join(", ")
    )
  })
}

pub fn write_tree_outputs(
  tree: &AnnotatedTreeView<'_>,
  outputs: &BTreeMap<TreeWriteKind, PathBuf>,
  branch_length_digits: Option<BranchLengthDigits>,
  command: CommandKind,
  log: &dyn LogSink,
) -> Result<(), Report> {
  write_tree_formats(tree, outputs, branch_length_digits, command, log)
    .wrap_err_with(|| format!("When writing the tree outputs of {}", command.stem()))
}

fn write_tree_formats(
  tree: &AnnotatedTreeView<'_>,
  outputs: &BTreeMap<TreeWriteKind, PathBuf>,
  branch_length_digits: Option<BranchLengthDigits>,
  command: CommandKind,
  log: &dyn LogSink,
) -> Result<(), Report> {
  let graph = tree.graph();
  let comments = if outputs.keys().copied().any(carries_comments) {
    nwk_node_comments(tree)?
  } else {
    NwkNodeComments::new()
  };
  for (kind, path) in outputs {
    match kind {
      TreeWriteKind::Nwk(annotations) => nwk_write_file(
        path,
        tree.tree(),
        graph.names,
        graph.tree_branch_lengths(),
        &nwk_options(*annotations, branch_length_digits),
        &comments,
      )?,
      TreeWriteKind::Nexus => nex_write_file(
        path,
        tree.tree(),
        graph.names,
        graph.tree_branch_lengths(),
        &nwk_options(NwkStyle::Beast, branch_length_digits),
        &comments,
      )?,
      TreeWriteKind::DivergenceNwk(annotations) => nwk_write_file(
        path,
        tree.tree(),
        graph.names,
        graph.divergence_branch_lengths,
        &nwk_options(*annotations, branch_length_digits),
        &comments,
      )?,
      TreeWriteKind::DivergenceNexus => nex_write_file(
        path,
        tree.tree(),
        graph.names,
        graph.divergence_branch_lengths,
        &nwk_options(NwkStyle::Beast, branch_length_digits),
        &comments,
      )?,
      TreeWriteKind::Auspice => json_write_file(
        path,
        &auspice_tree(tree, command, &generation_date())?,
        JsonPretty(false),
      )?,
      TreeWriteKind::MatPb | TreeWriteKind::MatJson | TreeWriteKind::GraphJson | TreeWriteKind::Dot => {},
    }
  }
  write_mat_outputs(
    tree,
    outputs.get(&TreeWriteKind::MatPb),
    outputs.get(&TreeWriteKind::MatJson),
    log,
  )
}

fn carries_comments(kind: TreeWriteKind) -> bool {
  match kind {
    TreeWriteKind::Nwk(annotations) | TreeWriteKind::DivergenceNwk(annotations) => annotations != NwkStyle::Plain,
    TreeWriteKind::Nexus | TreeWriteKind::DivergenceNexus => true,
    TreeWriteKind::Auspice
    | TreeWriteKind::MatPb
    | TreeWriteKind::MatJson
    | TreeWriteKind::GraphJson
    | TreeWriteKind::Dot => false,
  }
}

fn nwk_options(style: NwkStyle, branch_length_digits: Option<BranchLengthDigits>) -> NwkWriteOptions {
  NwkWriteOptions {
    style,
    weight_significant_digits: branch_length_digits.map(BranchLengthDigits::get),
    ..NwkWriteOptions::default()
  }
}

fn write_mat_outputs(
  tree: &AnnotatedTreeView<'_>,
  pb_path: Option<&PathBuf>,
  json_path: Option<&PathBuf>,
  log: &dyn LogSink,
) -> Result<(), Report> {
  if pb_path.is_none() && json_path.is_none() {
    return Ok(());
  }
  let mat = mat_tree(tree)?;
  if let Some(warning) = mat.gaps.warning() {
    progress_warn!(log, "{warning}");
  }
  if let Some(path) = pb_path {
    usher_mat_pb_write_file(path, &mat.tree)?;
  }
  if let Some(path) = json_path {
    json_write_file(path, &mat.tree, JsonPretty(false))?;
  }
  Ok(())
}

fn generation_date() -> String {
  Utc::now().format("%Y-%m-%d").to_string()
}
