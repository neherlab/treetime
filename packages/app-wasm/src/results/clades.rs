use crate::results::outputs::{FinishedRun, RunFiles, read_auspice, run_files};
use crate::results::tree::{DateInterval, ResultTree};
use crate::results::year_date::YearDate;
use crate::web_command::WebCommand;
use deser::{Deserialize, Serialize};
use eyre::Report;
use itertools::Itertools;
use schemars::JsonSchema;
use std::collections::BTreeMap;
use treetime_graph::clades::{CladeNode, TipIds, clade_keys, first_node_by_key};
use treetime_schema::skip_serializing_optionals;
use treetime_utils::make_report;

pub fn matched_ancestors(first: &ResultTree, second: &ResultTree) -> Vec<(usize, usize)> {
  let mut ids = TipIds::default();
  let first_keys = result_clade_keys(first, &mut ids);
  let second_keys = result_clade_keys(second, &mut ids);
  let second_nodes = first_node_by_index(&second_keys);
  first_node_by_index(&first_keys)
    .into_iter()
    .filter(|&(_, index)| !first.nodes[index].is_tip())
    .filter_map(|(key, index)| {
      let other = *second_nodes.get(key)?;
      (!second.nodes[other].is_tip()).then_some((index, other))
    })
    .sorted()
    .collect()
}

pub fn clade_in_runs(request: &CladeRequest) -> Result<CladeInRuns, Report> {
  let tree = read_result_tree(&request.run)?.ok_or_else(|| make_report!("the run wrote no Auspice tree"))?;
  let node = tree
    .find(&request.node)
    .ok_or_else(|| make_report!("the tree of the run has no node `{}`", request.node))?;

  let others = request
    .others
    .iter()
    .filter(|other| other.run.command == WebCommand::Timetree)
    .collect_vec();
  let mut unreadable_runs = vec![];
  let mut trees = vec![];
  for other in &others {
    match read_result_tree(&other.run) {
      Ok(Some(tree)) => trees.push((*other, tree)),
      Ok(None) => {},
      Err(err) => unreadable_runs.push(UnreadableRun {
        run: other.id.clone(),
        message: format!("{err:#}"),
      }),
    }
  }

  let found = clade_in_trees(&tree, node, trees.iter().map(|(_, tree)| tree));
  let matches = trees
    .iter()
    .zip(found)
    .filter_map(|((other, tree), index)| {
      let node = &tree.nodes[index?];
      Some(CladeMatch {
        run: other.id.clone(),
        title: other.title.clone(),
        node: node.name.clone(),
        date: node.date.clone(),
        date_interval: node.date_interval.clone(),
      })
    })
    .collect();
  Ok(CladeInRuns {
    matches,
    searched_runs: trees.len(),
    unreadable_runs,
  })
}

/// Request to find a clade of one run in other finished runs; the time-tree runs among them are searched.
#[derive(Clone, Debug, JsonSchema, Deserialize)]
#[schemars(deny_unknown_fields)]
#[deser(deny_unknown_fields)]
pub struct CladeRequest {
  /// Run whose tree holds the clade.
  pub run: FinishedRun,
  /// Name of the node at the top of the clade.
  pub node: String,
  /// Other finished runs to search.
  pub others: Vec<OtherRun>,
}

/// A finished run to search for a clade.
#[derive(Clone, Debug, JsonSchema, Deserialize)]
#[schemars(deny_unknown_fields)]
#[deser(deny_unknown_fields)]
pub struct OtherRun {
  /// Id of the run.
  pub id: String,
  /// Title of the run.
  pub title: String,
  /// The run and its output files.
  pub run: FinishedRun,
}

/// A clade of one run found in the other finished time-tree runs.
#[derive(Clone, Debug, PartialEq, JsonSchema, Serialize)]
pub struct CladeInRuns {
  /// Runs whose tree has a node with the same set of samples below it.
  pub matches: Vec<CladeMatch>,
  /// Number of other finished time-tree runs whose tree was read and searched.
  pub searched_runs: usize,
  /// Runs whose tree could not be read, with the reason.
  pub unreadable_runs: Vec<UnreadableRun>,
}

/// The node of another run with the same set of samples below it.
#[derive(Clone, Debug, PartialEq, JsonSchema, Serialize)]
#[deser(skip_serializing_optionals)]
#[schemars(transform = skip_serializing_optionals)]
pub struct CladeMatch {
  /// Id of the run.
  pub run: String,
  /// Title of the run.
  pub title: String,
  /// Name of the node in that run.
  pub node: String,
  /// Date of the node.
  pub date: Option<YearDate>,
  /// Confidence interval of the date.
  pub date_interval: Option<DateInterval>,
}

/// A run whose tree could not be read.
#[derive(Clone, Debug, PartialEq, Eq, JsonSchema, Serialize)]
pub struct UnreadableRun {
  /// Id of the run.
  pub run: String,
  /// Why the tree could not be read.
  pub message: String,
}

pub fn clade_in_trees<'a>(
  tree: &ResultTree,
  node: usize,
  others: impl IntoIterator<Item = &'a ResultTree>,
) -> Vec<Option<usize>> {
  let mut ids = TipIds::default();
  let keys = result_clade_keys(tree, &mut ids);
  others
    .into_iter()
    .map(|other| {
      let other_keys = result_clade_keys(other, &mut ids);
      first_node_by_index(&other_keys).get(keys[node].as_slice()).copied()
    })
    .collect()
}

fn result_clade_keys<'a>(tree: &'a ResultTree, ids: &mut TipIds<'a>) -> Vec<Vec<usize>> {
  let nodes = tree.nodes.iter().map(|node| CladeNode {
    parent: node.parent,
    tip: node.is_tip().then_some(node.name.as_str()),
  });
  clade_keys(nodes, ids)
}

fn first_node_by_index(keys: &[Vec<usize>]) -> BTreeMap<&[usize], usize> {
  first_node_by_key(keys.iter().map(Vec::as_slice).enumerate())
}

fn read_result_tree(run: &FinishedRun) -> Result<Option<ResultTree>, Report> {
  let RunFiles { output_files, .. } = run_files(run)?;
  read_auspice(&run.folder, &output_files)?
    .map(|auspice| ResultTree::from_auspice(&auspice))
    .transpose()
}
