use crate::alphabet::alphabet::{Alphabet, AlphabetName};
use crate::build::error::{MIN_SEQUENCES, TreeBuildError};
use crate::build::library::{ExpectedTips, LibraryRun, LibraryTree, build_with_library};
use crate::build::library_params::raxml_ng::{RaxmlNgDuplicates, RaxmlNgUndetermined};
use crate::build::method::{MethodArgs, MethodParams, ResolvedMethod, available_methods};
use crate::build::params::InvalidBuildParam;
use crate::build::pipeline::{BuildStats, NativeTree, build_native_nj, build_native_parsimony};
use crate::build::samples::{Samples, check_names};
use crate::cancel::Cancel;
use crate::error::OperationError;
use crate::o;
use crate::partition::resolve::PartitionPlan;
use crate::progress::{LogSink, StageSink};
use crate::progress_info;
use crate::seq::alignment::common_length;
use deser::{Deserialize, Serialize};
use eyre::Report;
use itertools::{Itertools, izip};
use schemars::JsonSchema;
use std::io;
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
  build_tree_with_partitions(request, None, cancel, stages, log)
}

pub fn build_tree_with_partitions(
  request: TreeBuildRequest<'_>,
  partitions: Option<&[PartitionPlan]>,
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
  let input = MethodInput::Alignment { names, seqs, partitions };
  finish_build(run_method(method, input, alphabet, seed, cancel, stages, log)?, log)
}

pub fn build_tree_streamed(
  records: impl IntoIterator<Item = Result<(String, Seq), Report>>,
  alphabet: &Alphabet,
  method: &MethodArgs,
  seed: u64,
  cancel: &dyn Cancel,
  stages: &dyn StageSink,
  log: &dyn LogSink,
) -> Result<BuiltTree, OperationError> {
  build_tree_streamed_with_partitions(records, alphabet, method, seed, |_| Ok(None), cancel, stages, log)
}

#[expect(
  clippy::too_many_arguments,
  reason = "streamed build accepts a lazy length-based partition resolver alongside the standard build parameters"
)]
pub fn build_tree_streamed_with_partitions(
  records: impl IntoIterator<Item = Result<(String, Seq), Report>>,
  alphabet: &Alphabet,
  method: &MethodArgs,
  seed: u64,
  resolve_partitions: impl FnOnce(usize) -> Result<Option<Vec<PartitionPlan>>, Report>,
  cancel: &dyn Cancel,
  stages: &dyn StageSink,
  log: &dyn LogSink,
) -> Result<BuiltTree, OperationError> {
  let method = resolve_method(method)?;
  check_alphabet(alphabet)?;
  let mut records = records.into_iter();
  if let MethodParams::NativeParsimony { parameters } = &method.params {
    let samples = Samples::encode(&mut records, alphabet, cancel).map_err(record_error)?;
    check_samples(samples.names())?;
    let base_partitions = resolve_partitions(samples.length()).map_err(OperationError::classify)?;
    let native = build_native_parsimony(
      samples,
      alphabet,
      parameters,
      seed,
      base_partitions.as_deref(),
      cancel,
      stages,
      log,
    )
    .map_err(OperationError::classify)?;
    return finish_build(native_tree(native, method.preset, method.params, seed), log);
  }
  let input = MethodInput::Records(&mut records);
  finish_build(run_method(method, input, alphabet, seed, cancel, stages, log)?, log)
}

fn finish_build(built: MethodTree, log: &dyn LogSink) -> Result<BuiltTree, OperationError> {
  let MethodTree {
    tree,
    stats,
    provenance,
    samples,
    partitions,
  } = built;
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
  Ok(BuiltTree {
    tree,
    provenance,
    samples,
    partitions,
  })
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
  pub samples: Option<Samples>,
  /// Finalized disjoint partition layout (including any discovered hypervariable partition),
  /// returned whenever base partitions or empirical hypervariable discovery were requested.
  pub partitions: Option<Vec<PartitionPlan>>,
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

fn run_method(
  method: ResolvedMethod,
  input: MethodInput<'_>,
  alphabet: &Alphabet,
  seed: u64,
  cancel: &dyn Cancel,
  stages: &dyn StageSink,
  log: &dyn LogSink,
) -> Result<MethodTree, OperationError> {
  let ResolvedMethod { preset, params } = method;
  let (library, library_input) = match &params {
    MethodParams::NativeParsimony { parameters } => {
      let partitions = input.partitions();
      let samples = input.into_samples(alphabet, cancel)?;
      let native = build_native_parsimony(samples, alphabet, parameters, seed, partitions, cancel, stages, log)
        .map_err(OperationError::classify)?;
      return Ok(native_tree(native, preset, params, seed));
    },
    MethodParams::NativeNj { parameters } => {
      let samples = input.into_samples(alphabet, cancel)?;
      let native =
        build_native_nj(samples, alphabet, parameters, seed, cancel, stages, log).map_err(OperationError::classify)?;
      return Ok(native_tree(native, preset, params, seed));
    },
    MethodParams::Cmaple { parameters } => (Library::Cmaple, parameters.library_input()),
    MethodParams::Iqtree { parameters } => (Library::Iqtree, parameters.library_input()),
    MethodParams::Fasttree { parameters } => (Library::Fasttree, parameters.library_input()),
    MethodParams::RaxmlNg { parameters } => (Library::RaxmlNg, parameters.library_input()),
    MethodParams::Raxml8 { parameters } => (Library::Raxml8, parameters.library_input()),
    MethodParams::Veryfasttree { parameters } => (Library::Veryfasttree, parameters.library_input()),
  };
  let buffered: (Vec<String>, Vec<Seq>);
  let (names, seqs) = match input {
    MethodInput::Alignment { names, seqs, .. } => (names, seqs),
    MethodInput::Records(records) => {
      buffered = records.process_results(|rows| rows.unzip()).map_err(record_error)?;
      check_alignment(&buffered.0, &buffered.1, alphabet)?;
      (buffered.0.as_slice(), buffered.1.as_slice())
    },
  };
  let run = LibraryRun {
    method: params.method(),
    library,
    input: library_input,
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
    samples: None,
    partitions: None,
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

fn check_alignment(names: &[String], seqs: &[Seq], alphabet: &Alphabet) -> Result<(), OperationError> {
  if names.len() != seqs.len() {
    return Err(OperationError::InvalidParams(make_internal_report!(
      "The tree build received {} and {}",
      counted(names.len(), "name"),
      counted(seqs.len(), "sequence")
    )));
  }
  check_alphabet(alphabet)?;
  check_samples(names)?;
  common_length(izip!(names, seqs).map(|(name, seq)| (name.as_str(), seq))).map_err(OperationError::InvalidInput)?;
  Ok(())
}

fn check_alphabet(alphabet: &Alphabet) -> Result<(), OperationError> {
  let alphabet = alphabet.name();
  if alphabet != AlphabetName::Nuc {
    return Err(data_error(TreeBuildError::NonNucleotideAlphabet { alphabet }));
  }
  Ok(())
}

enum MethodInput<'a> {
  Alignment {
    names: &'a [String],
    seqs: &'a [Seq],
    partitions: Option<&'a [PartitionPlan]>,
  },
  Records(&'a mut dyn Iterator<Item = Result<(String, Seq), Report>>),
}

impl<'a> MethodInput<'a> {
  fn partitions(&self) -> Option<&'a [PartitionPlan]> {
    match self {
      Self::Alignment { partitions, .. } => *partitions,
      Self::Records(_) => None,
    }
  }

  fn into_samples(self, alphabet: &Alphabet, cancel: &dyn Cancel) -> Result<Samples, OperationError> {
    match self {
      Self::Alignment { names, seqs, .. } => {
        Samples::encode(izip!(names.iter().cloned(), seqs).map(Ok), alphabet, cancel).map_err(OperationError::classify)
      },
      Self::Records(records) => {
        let samples = Samples::encode(records, alphabet, cancel).map_err(record_error)?;
        check_samples(samples.names())?;
        Ok(samples)
      },
    }
  }
}

fn check_samples(names: &[String]) -> Result<(), OperationError> {
  if names.len() < MIN_SEQUENCES {
    return Err(data_error(TreeBuildError::TooFewSequences { count: names.len() }));
  }
  check_names(names).map_err(data_error)
}

fn data_error(error: TreeBuildError) -> OperationError {
  OperationError::InvalidInput(Report::new(error))
}

fn record_error(report: Report) -> OperationError {
  match OperationError::classify(report) {
    OperationError::InferenceFailed(report) if report.downcast_ref::<io::Error>().is_some() => {
      OperationError::SourceFailed(report)
    },
    OperationError::InferenceFailed(report) => OperationError::InvalidInput(report),
    error @ (OperationError::InvalidParams(..)
    | OperationError::InvalidInput(..)
    | OperationError::SourceFailed(..)
    | OperationError::Cancelled
    | OperationError::SinkFailed(..)) => error,
  }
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

fn native_tree(native: NativeTree, preset: String, parameters: MethodParams, seed: u64) -> MethodTree {
  let NativeTree {
    tree,
    stats,
    samples,
    partitions,
  } = native;
  MethodTree {
    tree,
    stats: Some(stats),
    samples: Some(samples),
    partitions,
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
  samples: Option<Samples>,
  partitions: Option<Vec<PartitionPlan>>,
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
