#[cfg(target_os = "emscripten")]
use crate::direct::run;
use crate::ffi::{BuildFn, FreeResultFn};
#[cfg(tt_cmaple)]
use crate::ffi::{tt_cmaple_build, tt_cmaple_free_result};
#[cfg(tt_fasttree)]
use crate::ffi::{tt_fasttree_build, tt_fasttree_free_result};
#[cfg(tt_iqtree)]
use crate::ffi::{tt_iqtree_build, tt_iqtree_free_result};
#[cfg(not(target_os = "emscripten"))]
use crate::worker::run;
use derive_more::{Display, Error};

const IQTREE_SEED_BOUND: u64 = 1 << 31;
const FASTTREE_SEED_BOUND: u64 = 1 << 30;

pub fn build(library: Library, request: Request, callbacks: &dyn Callbacks) -> Result<Built, BuildError> {
  let Some(entry) = library.entry() else {
    return Err(BuildError::new(library, BuildErrorKind::Unavailable, String::new()));
  };
  run(library, entry, request, callbacks)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Library {
  Cmaple,
  Iqtree,
  Fasttree,
}

impl Library {
  pub const fn name(self) -> &'static str {
    match self {
      Self::Cmaple => "CMAPLE",
      Self::Iqtree => "IQ-TREE",
      Self::Fasttree => "FastTree",
    }
  }

  pub const fn is_available(self) -> bool {
    self.entry().is_some()
  }

  pub const fn seed_bound(self) -> Option<u64> {
    match self {
      Self::Cmaple => None,
      Self::Iqtree => Some(IQTREE_SEED_BOUND),
      Self::Fasttree => Some(FASTTREE_SEED_BOUND),
    }
  }

  pub(crate) const fn has_openmp(self) -> bool {
    match self {
      Self::Cmaple => cfg!(tt_cmaple_omp),
      Self::Iqtree => cfg!(tt_iqtree_omp),
      Self::Fasttree => cfg!(tt_fasttree_omp),
    }
  }

  const fn entry(self) -> Option<Entry> {
    match self {
      Self::Cmaple => CMAPLE,
      Self::Iqtree => IQTREE,
      Self::Fasttree => FASTTREE,
    }
  }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Request {
  pub names: Vec<String>,
  pub sequences: Vec<String>,
  pub model: String,
  pub options: Vec<String>,
  pub seed: u64,
  pub threads: u32,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Built {
  pub newick: String,
  pub version: String,
  pub threads: u32,
}

pub trait Callbacks: Sync {
  fn log(&self, level: LogLevel, line: &str);
  fn progress(&self, fraction: f64);
  fn is_cancelled(&self) -> bool;
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum LogLevel {
  Error,
  Warning,
  Info,
  Debug,
}

#[derive(Clone, Debug, PartialEq, Eq, Display, Error)]
#[display("{}", error_text(*library, *kind, message))]
pub struct BuildError {
  pub library: Library,
  pub kind: BuildErrorKind,
  pub message: String,
}

impl BuildError {
  pub(crate) const fn new(library: Library, kind: BuildErrorKind, message: String) -> Self {
    Self { library, kind, message }
  }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BuildErrorKind {
  Unavailable,
  InvalidInput,
  InvalidParameters,
  Cancelled,
  OutOfMemory,
  Internal,
}

#[derive(Clone, Copy)]
pub(crate) struct Entry {
  pub(crate) build: BuildFn,
  pub(crate) free_result: FreeResultFn,
}

#[cfg(tt_cmaple)]
const CMAPLE: Option<Entry> = Some(Entry {
  build: tt_cmaple_build,
  free_result: tt_cmaple_free_result,
});

#[cfg(not(tt_cmaple))]
const CMAPLE: Option<Entry> = None;

#[cfg(tt_iqtree)]
const IQTREE: Option<Entry> = Some(Entry {
  build: tt_iqtree_build,
  free_result: tt_iqtree_free_result,
});

#[cfg(not(tt_iqtree))]
const IQTREE: Option<Entry> = None;

#[cfg(tt_fasttree)]
const FASTTREE: Option<Entry> = Some(Entry {
  build: tt_fasttree_build,
  free_result: tt_fasttree_free_result,
});

#[cfg(not(tt_fasttree))]
const FASTTREE: Option<Entry> = None;

fn error_text(library: Library, kind: BuildErrorKind, message: &str) -> String {
  let name = library.name();
  let summary = match kind {
    BuildErrorKind::Unavailable => format!("{name} is not linked into this build of TreeTime"),
    BuildErrorKind::InvalidInput => format!("{name} rejected the alignment"),
    BuildErrorKind::InvalidParameters => format!("{name} rejected the parameters"),
    BuildErrorKind::Cancelled => format!("{name} stopped because the tree build was cancelled"),
    BuildErrorKind::OutOfMemory => format!("{name} ran out of memory"),
    BuildErrorKind::Internal => format!("{name} failed"),
  };
  if message.is_empty() {
    summary
  } else {
    format!("{summary}: {message}")
  }
}
