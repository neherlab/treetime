use crate::build::error::TreeBuildError;
use crate::build::library_params::input::{LibraryInput, LibraryOutgroup};
use crate::build::method::{BuildMethod, available_methods};
use crate::cancel::Cancel;
use crate::error::OperationError;
use crate::o;
use crate::progress::{LogLevel, LogSink, StageSink};
use crate::{progress_info, progress_log};
use eyre::Report;
use itertools::{Itertools, chain};
use regex::{Captures, Regex};
use std::borrow::Cow;
use std::collections::BTreeMap;
use std::sync::LazyLock;
use treetime_graph::key_map::NodeMap;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::node_names::{InputNodeNames, NodeNames};
use treetime_io::nwk::{NwkParse, nwk_read};
use treetime_phylo_sys::{BuildError, BuildErrorKind, Built, Callbacks, Library, Request, build};
use treetime_primitives::Seq;
use treetime_utils::cast::u32_to_usize;
use treetime_utils::fmt::string::counted;
use treetime_utils::make_report;

static GENERATED_NAME: LazyLock<Regex> = LazyLock::new(|| {
  #[expect(clippy::unwrap_used, reason = "the pattern is a valid regular expression")]
  Regex::new(r"\bt(\d+)\b").unwrap()
});

pub(crate) fn build_with_library(
  run: LibraryRun,
  names: &[String],
  seqs: &[Seq],
  cancel: &dyn Cancel,
  stages: &dyn StageSink,
  log: &dyn LogSink,
) -> Result<LibraryTree, OperationError> {
  let LibraryRun {
    method,
    library,
    input: LibraryInput {
      model,
      options,
      outgroup,
    },
    expected_tips,
    seed,
  } = run;
  let options = chain!(options, outgroup_options(outgroup, names)?).collect_vec();
  let library_seed = library.library_seed(seed);
  let requested = rayon::current_num_threads();
  let request = Request {
    names: (0..names.len()).map(generated_name).collect(),
    sequences: seqs.iter().map(|seq| seq.as_str().to_owned()).collect(),
    model,
    options,
    seed: library_seed,
    threads: u32::try_from(requested).unwrap_or(u32::MAX),
  };
  let callbacks = LibraryCallbacks {
    library,
    names,
    stage: format!("Building the tree with {}", library.name()),
    cancel,
    stages,
    log,
  };
  let Built {
    newick,
    version,
    threads,
  } = build(library, request, &callbacks).map_err(|error| library_error(method, error, names))?;
  let threads = u32_to_usize(threads);
  if threads < requested {
    progress_info!(
      log,
      "{} ran with {} in place of {}, the most that its archive in this build of TreeTime supports on this machine",
      library.name(),
      counted(threads, "thread"),
      requested
    );
  }
  let tree = library_tree(&newick, names, expected_tips).map_err(|report| {
    OperationError::InferenceFailed(report.wrap_err(format!("When reading the tree that {} built", library.name())))
  })?;
  Ok(LibraryTree {
    tree,
    version,
    library_seed: (library_seed != seed).then_some(library_seed),
    threads,
  })
}

#[derive(Clone, Debug, PartialEq)]
pub(crate) struct LibraryRun {
  pub(crate) method: BuildMethod,
  pub(crate) library: Library,
  pub(crate) input: LibraryInput,
  pub(crate) expected_tips: ExpectedTips,
  pub(crate) seed: u64,
}

#[derive(Debug)]
pub(crate) struct LibraryTree {
  pub(crate) tree: NwkParse,
  pub(crate) version: String,
  pub(crate) library_seed: Option<u64>,
  pub(crate) threads: usize,
}

fn outgroup_options(outgroup: Option<LibraryOutgroup>, names: &[String]) -> Result<Vec<String>, OperationError> {
  let Some(LibraryOutgroup { flag, samples }) = outgroup else {
    return Ok(vec![]);
  };
  let generated = samples
    .iter()
    .map(|sample| {
      names
        .iter()
        .position(|name| name == sample)
        .map(generated_name)
        .ok_or_else(|| {
          OperationError::InvalidParams(make_report!(
            "The outgroup names the sample '{sample}', which is not in the alignment"
          ))
        })
    })
    .collect::<Result<Vec<_>, _>>()?;
  Ok(vec![o!(flag), generated.join(",")])
}

fn library_error(method: BuildMethod, error: BuildError, names: &[String]) -> OperationError {
  let BuildError { library, kind, message } = error;
  let error = BuildError {
    library,
    kind,
    message: restore_names(&message, names).into_owned(),
  };
  match kind {
    BuildErrorKind::Unavailable => OperationError::InvalidInput(Report::new(TreeBuildError::Unavailable {
      method,
      available: available_methods(),
    })),
    BuildErrorKind::Cancelled => OperationError::Cancelled,
    BuildErrorKind::InvalidInput => OperationError::InvalidInput(Report::new(error)),
    BuildErrorKind::InvalidParameters => OperationError::InvalidParams(Report::new(error)),
    BuildErrorKind::OutOfMemory | BuildErrorKind::Internal => OperationError::InferenceFailed(Report::new(error)),
  }
}

fn library_tree(newick: &str, names: &[String], expected_tips: ExpectedTips) -> Result<NwkParse, Report> {
  let NwkParse {
    graph,
    names: node_names,
    unnamed_nodes,
    branch_lengths,
    ..
  } = nwk_read(newick.as_bytes())?;
  let tips: BTreeMap<usize, GraphNodeKey> = graph
    .get_leaves()
    .map(|leaf| {
      let key = leaf.key();
      tip_index(node_names.pairing_name(key), names.len()).map(|index| (index, key))
    })
    .try_collect()?;
  let leaves = graph.get_leaves().count();
  let invalid_tips = match expected_tips {
    ExpectedTips::All => tips.len() != names.len() || leaves != names.len(),
    ExpectedTips::Subset => leaves == 0 || tips.len() != leaves,
  };
  if invalid_tips {
    return Err(make_report!(
      "The tree has {} with {} distinct sequence names, but the alignment has {}",
      counted(leaves, "tip"),
      tips.len(),
      counted(names.len(), "sequence")
    ));
  }
  let tip_names: NodeMap<String> = tips
    .into_iter()
    .map(|(index, key)| (key, names[index].clone()))
    .collect();
  let input_names = graph
    .get_nodes()
    .map(|node| {
      let key = node.key();
      let name = tip_names
        .get(key)
        .cloned()
        .or_else(|| (!unnamed_nodes.contains(&key)).then(|| node_names[key].to_owned()));
      (key, name)
    })
    .collect();
  let InputNodeNames {
    names,
    unnamed_nodes,
    duplicate_names,
  } = if leaves < names.len() {
    NodeNames::from_input_with_reserved(input_names, &graph, names)?
  } else {
    NodeNames::from_input(input_names, &graph)?
  };
  Ok(NwkParse {
    graph,
    names,
    unnamed_nodes,
    branch_lengths,
    duplicate_names,
  })
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum ExpectedTips {
  All,
  Subset,
}

fn tip_index(name: &str, count: usize) -> Result<usize, Report> {
  name
    .strip_prefix('t')
    .and_then(generated_index)
    .filter(|&index| index < count && generated_name(index) == name)
    .ok_or_else(|| make_report!("The tree has the tip '{name}', which names no sequence of the alignment"))
}

fn generated_name(index: usize) -> String {
  format!("t{index}")
}

struct LibraryCallbacks<'a> {
  library: Library,
  names: &'a [String],
  stage: String,
  cancel: &'a dyn Cancel,
  stages: &'a dyn StageSink,
  log: &'a dyn LogSink,
}

impl Callbacks for LibraryCallbacks<'_> {
  fn log(&self, level: treetime_phylo_sys::LogLevel, line: &str) {
    let level = match level {
      treetime_phylo_sys::LogLevel::Error => LogLevel::Error,
      treetime_phylo_sys::LogLevel::Warning => LogLevel::Warn,
      treetime_phylo_sys::LogLevel::Info => LogLevel::Debug,
      treetime_phylo_sys::LogLevel::Debug => LogLevel::Trace,
    };
    progress_log!(
      self.log,
      level,
      "{}: {}",
      self.library.name(),
      restore_names(line, self.names)
    );
  }

  fn progress(&self, fraction: f64) {
    self.stages.report(&self.stage, fraction.clamp(0.0, 1.0), "");
  }

  fn is_cancelled(&self) -> bool {
    self.cancel.is_cancelled()
  }
}

fn restore_names<'a>(text: &'a str, names: &[String]) -> Cow<'a, str> {
  GENERATED_NAME.replace_all(text, |captures: &Captures<'_>| {
    captures
      .get(1)
      .and_then(|index| generated_index(index.as_str()))
      .and_then(|index| names.get(index))
      .map_or_else(|| captures[0].to_owned(), |name| format!("'{name}'"))
  })
}

#[cfg_attr(
  dylint_lib = "custom",
  expect(
    result_defaulted,
    reason = "only a decimal index identifies a generated name; other tokens keep their text in logs and fail tip validation"
  )
)]
fn generated_index(token: &str) -> Option<usize> {
  token.parse().ok()
}

#[cfg(test)]
mod tests {
  use super::{ExpectedTips, library_tree, outgroup_options};
  use crate::build::library_params::input::LibraryOutgroup;
  use crate::error::OperationError;
  use crate::{o, vec_of_owned};
  use eyre::Report;
  use maplit::{btreemap, btreeset};
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use std::collections::{BTreeMap, BTreeSet};
  use treetime_utils::{assert_error, make_report};

  #[rustfmt::skip]
  #[rstest]
  #[case::none(
    None,
    vec![]
  )]
  #[case::raxml_ng_preserves_order_and_escapes_commas_via_generated_labels(
    Some(LibraryOutgroup { flag: "--outgroup", samples: vec_of_owned!["c,3;[d]|e", "sample one"] }),
    vec_of_owned!["--outgroup", "t2,t0"]
  )]
  #[case::raxml8_single_sample(
    Some(LibraryOutgroup { flag: "-o", samples: vec_of_owned!["f'g\"h"] }),
    vec_of_owned!["-o", "t3"]
  )]
  #[trace]
  fn test_outgroup_options_maps_sample_names_to_generated_labels(
    #[case] outgroup: Option<LibraryOutgroup>,
    #[case] expected: Vec<String>,
  ) -> Result<(), Report> {
    let names = vec_of_owned!["sample one", "hCoV-19/A (2):x", "c,3;[d]|e", "f'g\"h"];
    let actual = outgroup_options(outgroup, &names).map_err(OperationError::into_report)?;
    assert_eq!(expected, actual);
    Ok(())
  }

  #[test]
  fn test_outgroup_options_rejects_unknown_sample() {
    let names = vec_of_owned!["sample one", "hCoV-19/A (2):x", "c,3;[d]|e", "f'g\"h"];
    let outgroup = Some(LibraryOutgroup {
      flag: "--outgroup",
      samples: vec_of_owned!["sample one", "missing"],
    });
    let actual = outgroup_options(outgroup, &names).map_err(|error| match error {
      OperationError::InvalidParams(report) => report,
      other @ (OperationError::InvalidInput(..)
      | OperationError::SourceFailed(..)
      | OperationError::Cancelled
      | OperationError::InferenceFailed(..)
      | OperationError::SinkFailed(..)) => make_report!("expected OperationError::InvalidParams, got {other:?}"),
    });
    assert_error!(
      actual,
      "The outgroup names the sample 'missing', which is not in the alignment"
    );
  }

  #[test]
  fn test_library_tree_accepts_subset_with_index_gaps_and_reserves_removed_names() -> Result<(), Report> {
    let names = vec_of_owned![
      "NODE_0000000",
      "sample one",
      "c,3;[d]|e",
      "NODE_0000002",
      "f'g\"h",
      "hCoV-19/A (2):x"
    ];
    let parsed = library_tree(
      "((t1:0.1,t2:0.2):0.3,(t4:0.4,t5:0.5):0.6);",
      &names,
      ExpectedTips::Subset,
    )?;

    let tips: BTreeMap<String, Option<f64>> = parsed
      .graph
      .get_leaves()
      .map(|leaf| {
        let key = leaf.key();
        let edge = leaf.inbound()[0];
        (parsed.names[key].to_owned(), parsed.branch_lengths[edge])
      })
      .collect();
    let internal: BTreeSet<String> = parsed
      .graph
      .get_internal_nodes()
      .map(|node| parsed.names[node.key()].to_owned())
      .collect();

    assert_eq!(
      btreemap! {
        o!("sample one") => Some(0.1),
        o!("c,3;[d]|e") => Some(0.2),
        o!("f'g\"h") => Some(0.4),
        o!("hCoV-19/A (2):x") => Some(0.5),
      },
      tips
    );
    assert_eq!(
      btreeset! { o!("NODE_0000001"), o!("NODE_0000003"), o!("NODE_0000004") },
      internal
    );
    Ok(())
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::subset_rejected_when_all_expected(
    "((t1:0.1,t2:0.2):0.3,(t4:0.4,t5:0.5):0.6);",
    ExpectedTips::All,
    "The tree has 4 tips with 4 distinct sequence names, but the alignment has 6 sequences"
  )]
  #[case::duplicate_tip_rejected_in_subset_mode(
    "((t1:0.1,t1:0.2):0.3,(t4:0.4,t5:0.5):0.6);",
    ExpectedTips::Subset,
    "The tree has 4 tips with 3 distinct sequence names, but the alignment has 6 sequences"
  )]
  #[case::unknown_tip_rejected_in_subset_mode(
    "((t1:0.1,t6:0.2):0.3,(t4:0.4,t5:0.5):0.6);",
    ExpectedTips::Subset,
    "The tree has the tip 't6', which names no sequence of the alignment"
  )]
  #[trace]
  fn test_library_tree_rejects_invalid_tip_sets(
    #[case] newick: &str,
    #[case] expected_tips: ExpectedTips,
    #[case] expected_error: &str,
  ) {
    let names = vec_of_owned![
      "NODE_0000000",
      "sample one",
      "c,3;[d]|e",
      "NODE_0000002",
      "f'g\"h",
      "hCoV-19/A (2):x"
    ];
    assert_error!(library_tree(newick, &names, expected_tips), expected_error);
  }
}
