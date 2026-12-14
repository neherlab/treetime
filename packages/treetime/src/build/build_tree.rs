use crate::alphabet::alphabet::{Alphabet, AlphabetName};
use crate::build::error::{MIN_SEQUENCES, TreeBuildError};
use crate::build::library::{ExpectedTips, LibraryRun, LibraryTree, build_with_library};
use crate::build::library_params::raxml_ng::{RaxmlNgDuplicates, RaxmlNgUndetermined};
use crate::build::method::{MethodArgs, MethodParams, ResolvedMethod, available_methods};
use crate::build::params::InvalidBuildParam;
use crate::build::pipeline::{BuildStats, NativeTree, build_native_nj, build_native_parsimony};
use crate::cancel::Cancel;
use crate::error::OperationError;
use crate::o;
use crate::progress::{LogSink, StageSink};
use crate::progress_info;
use crate::seq::alignment::common_length;
use deser::{Deserialize, Serialize};
use eyre::Report;
use itertools::{Itertools, izip};
use schemars::JsonSchema;
use treetime_io::nwk::NwkParse;
use treetime_phylo_sys::Library;
use treetime_primitives::Seq;
use treetime_utils::fmt::string::counted;
use treetime_utils::io::json::{JsonPretty, json_write_str};
use treetime_utils::make_internal_report;

pub fn build_tree(
  request: TreeBuildRequest<'_>,
  cancel: &dyn Cancel,
  stages: &dyn StageSink,
  log: &dyn LogSink,
) -> Result<BuiltTree, OperationError> {
  let TreeBuildRequest {
    names,
    seqs,
    alphabet,
    method,
    seed,
  } = request;
  check_alignment(names, seqs, alphabet)?;
  let method = resolve_method(&method)?;
  let MethodTree {
    tree,
    stats,
    provenance,
  } = run_method(method, names, seqs, alphabet, seed, cancel, stages, log)?;
  if let Some(stats) = stats {
    stats.log(log);
  }
  progress_info!(
    log,
    "Built the tree with {} {}, preset {}, seed {}, {}",
    provenance.parameters.method(),
    provenance.library_version,
    provenance.preset,
    provenance.seed,
    counted(provenance.threads, "thread")
  );
  let record = json_write_str(&provenance, JsonPretty(false)).map_err(OperationError::SinkFailed)?;
  progress_info!(log, "Tree build record: {record}");
  Ok(BuiltTree { tree, provenance })
}

#[derive(Clone, Debug)]
pub struct TreeBuildRequest<'a> {
  pub names: &'a [String],
  pub seqs: &'a [Seq],
  pub alphabet: &'a Alphabet,
  pub method: MethodArgs,
  pub seed: u64,
}

#[derive(Debug)]
pub struct BuiltTree {
  pub tree: NwkParse,
  pub provenance: TreeBuildProvenance,
}

/// How TreeTime built the tree.
#[derive(Clone, Debug, PartialEq, JsonSchema, Serialize, Deserialize)]
pub struct TreeBuildProvenance {
  /// Method that built the tree, with its complete parameters.
  #[deser(flatten)]
  #[schemars(flatten)]
  pub parameters: MethodParams,
  /// Version of the program that built the tree: the version of TreeTime for the native methods, otherwise the
  /// version of the library.
  pub library_version: String,
  /// Preset that supplied every parameter that the run did not set.
  pub preset: String,
  /// Seed of the run.
  pub seed: u64,
  /// Seed that the library received, when the library takes the seed of the run in another form.
  #[deser(skip_serializing_if = Option::is_none)]
  pub library_seed: Option<u64>,
  /// Number of threads that built the tree. With `native-parsimony`, `native-nj`, and `cmaple`, the same input,
  /// parameters, seed, and number of threads give the same tree; with `raxml8`, `raxml-ng`, and `veryfasttree`
  /// (`threads_mode: deterministic`), the same tree also requires the same target and CPU kernel (and C library for
  /// `raxml-ng`). Another number of threads can give another tree. `iqtree`, `fasttree` with more than 1 thread, and
  /// `veryfasttree` with `threads_mode: fast` can vary across reruns.
  pub threads: usize,
}

fn check_alignment(names: &[String], seqs: &[Seq], alphabet: &Alphabet) -> Result<(), OperationError> {
  if names.len() != seqs.len() {
    return Err(OperationError::InvalidParams(make_internal_report!(
      "The tree build received {} and {}",
      counted(names.len(), "name"),
      counted(seqs.len(), "sequence")
    )));
  }
  let alphabet = alphabet.name();
  if alphabet != AlphabetName::Nuc {
    return Err(data_error(TreeBuildError::NonNucleotideAlphabet { alphabet }));
  }
  if seqs.len() < MIN_SEQUENCES {
    return Err(data_error(TreeBuildError::TooFewSequences { count: seqs.len() }));
  }
  let unnamed = names
    .iter()
    .positions(String::is_empty)
    .map(|index| index + 1)
    .collect_vec();
  if !unnamed.is_empty() {
    return Err(data_error(TreeBuildError::EmptyNames { numbers: unnamed }));
  }
  let duplicates = names.iter().duplicates().cloned().collect_vec();
  if !duplicates.is_empty() {
    return Err(data_error(TreeBuildError::DuplicateNames { names: duplicates }));
  }
  common_length(izip!(names, seqs).map(|(name, seq)| (name.as_str(), seq))).map_err(OperationError::InvalidInput)?;
  Ok(())
}

fn data_error(error: TreeBuildError) -> OperationError {
  OperationError::InvalidInput(Report::new(error))
}

fn resolve_method(args: &MethodArgs) -> Result<ResolvedMethod, OperationError> {
  let method = args.method();
  if !method.capability().available {
    return Err(data_error(TreeBuildError::Unavailable {
      method,
      available: available_methods(),
    }));
  }
  args.resolve().map_err(invalid_params)
}

#[expect(
  clippy::too_many_arguments,
  reason = "the alignment, the method, the seed, and the three sinks of the build are independent inputs"
)]
fn run_method(
  method: ResolvedMethod,
  names: &[String],
  seqs: &[Seq],
  alphabet: &Alphabet,
  seed: u64,
  cancel: &dyn Cancel,
  stages: &dyn StageSink,
  log: &dyn LogSink,
) -> Result<MethodTree, OperationError> {
  let ResolvedMethod { preset, params } = method;
  let (library, input) = match &params {
    MethodParams::NativeParsimony { parameters } => {
      let NativeTree { tree, stats } = build_native_parsimony(seqs, names, alphabet, parameters, seed, cancel, stages)
        .map_err(OperationError::classify)?;
      return Ok(native_tree(tree, stats, preset, params, seed));
    },
    MethodParams::NativeNj { parameters } => {
      let NativeTree { tree, stats } =
        build_native_nj(seqs, names, alphabet, parameters, seed, cancel, stages).map_err(OperationError::classify)?;
      return Ok(native_tree(tree, stats, preset, params, seed));
    },
    MethodParams::Cmaple { parameters } => (Library::Cmaple, parameters.library_input()),
    MethodParams::Iqtree { parameters } => (Library::Iqtree, parameters.library_input()),
    MethodParams::Fasttree { parameters } => (Library::Fasttree, parameters.library_input()),
    MethodParams::RaxmlNg { parameters } => (Library::RaxmlNg, parameters.library_input()),
    MethodParams::Raxml8 { parameters } => (Library::Raxml8, parameters.library_input()),
    MethodParams::Veryfasttree { parameters } => (Library::Veryfasttree, parameters.library_input()),
  };
  let run = LibraryRun {
    method: params.method(),
    library,
    input,
    expected_tips: expected_tips(&params),
    seed,
  };
  let LibraryTree {
    tree,
    version,
    library_seed,
    threads,
  } = build_with_library(run, names, seqs, cancel, stages, log)?;
  Ok(MethodTree {
    tree,
    stats: None,
    provenance: TreeBuildProvenance {
      parameters: params,
      library_version: version,
      preset,
      seed,
      library_seed,
      threads,
    },
  })
}

fn expected_tips(params: &MethodParams) -> ExpectedTips {
  if matches!(
    params,
    MethodParams::RaxmlNg { parameters }
      if parameters.undetermined_sequences == RaxmlNgUndetermined::Remove
        || parameters.duplicate_sequences == RaxmlNgDuplicates::Remove
  ) {
    ExpectedTips::Subset
  } else {
    ExpectedTips::All
  }
}

fn invalid_params(error: InvalidBuildParam) -> OperationError {
  OperationError::InvalidParams(Report::new(error))
}

fn native_tree(tree: NwkParse, stats: BuildStats, preset: String, parameters: MethodParams, seed: u64) -> MethodTree {
  MethodTree {
    tree,
    stats: Some(stats),
    provenance: TreeBuildProvenance {
      library_version: o!(env!("CARGO_PKG_VERSION")),
      preset,
      parameters,
      seed,
      library_seed: None,
      threads: rayon::current_num_threads(),
    },
  }
}

struct MethodTree {
  tree: NwkParse,
  stats: Option<BuildStats>,
  provenance: TreeBuildProvenance,
}
