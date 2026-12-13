#[cfg(target_os = "emscripten")]
use crate::direct::run;
use crate::ffi::{BuildFn, FreeResultFn};
#[cfg(tt_cmaple)]
use crate::ffi::{tt_cmaple_build, tt_cmaple_free_result};
#[cfg(tt_fasttree)]
use crate::ffi::{tt_fasttree_build, tt_fasttree_free_result};
#[cfg(tt_iqtree)]
use crate::ffi::{tt_iqtree_build, tt_iqtree_free_result};
#[cfg(tt_raxml8)]
use crate::ffi::{tt_raxml8_build, tt_raxml8_free_result};
#[cfg(tt_raxmlng)]
use crate::ffi::{tt_raxmlng_build, tt_raxmlng_free_result};
#[cfg(tt_veryfasttree)]
use crate::ffi::{tt_veryfasttree_build, tt_veryfasttree_free_result};
#[cfg(not(target_os = "emscripten"))]
use crate::worker::run;
use derive_more::{Display, Error};
use std::ops::RangeInclusive;

const IQTREE_SEEDS: RangeInclusive<u64> = 0..=(1 << 31) - 1;
const FASTTREE_SEEDS: RangeInclusive<u64> = 0..=(1 << 30) - 1;
const RAXMLNG_SEEDS: RangeInclusive<u64> = 0..=(1 << 31) - 1;
const RAXML8_SEEDS: RangeInclusive<u64> = 1..=(1 << 63) - 1;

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
  RaxmlNg,
  Raxml8,
  Veryfasttree,
}

impl Library {
  pub const fn name(self) -> &'static str {
    match self {
      Self::Cmaple => "CMAPLE",
      Self::Iqtree => "IQ-TREE",
      Self::Fasttree => "FastTree",
      Self::RaxmlNg => "RAxML-NG",
      Self::Raxml8 => "RAxML 8",
      Self::Veryfasttree => "VeryFastTree",
    }
  }

  pub const fn is_available(self) -> bool {
    self.entry().is_some()
  }

  pub const fn seed_range(self) -> Option<RangeInclusive<u64>> {
    match self {
      Self::Cmaple | Self::Veryfasttree => None,
      Self::Iqtree => Some(IQTREE_SEEDS),
      Self::Fasttree => Some(FASTTREE_SEEDS),
      Self::RaxmlNg => Some(RAXMLNG_SEEDS),
      Self::Raxml8 => Some(RAXML8_SEEDS),
    }
  }

  pub fn library_seed(self, seed: u64) -> u64 {
    match self.seed_range() {
      Some(range) if !range.contains(&seed) => range.start() + seed % (range.end() - range.start() + 1),
      _ => seed,
    }
  }

  pub(crate) const fn thread_kind(self) -> ThreadKind {
    match self {
      Self::Cmaple => openmp_kind(cfg!(tt_cmaple_omp)),
      Self::Iqtree => openmp_kind(cfg!(tt_iqtree_omp)),
      Self::Fasttree => openmp_kind(cfg!(tt_fasttree_omp)),
      Self::RaxmlNg => pthreads_kind(cfg!(tt_raxmlng_pthreads)),
      Self::Raxml8 => pthreads_kind(cfg!(tt_raxml8_pthreads)),
      Self::Veryfasttree => openmp_kind(cfg!(tt_veryfasttree_omp)),
    }
  }

  const fn entry(self) -> Option<Entry> {
    match self {
      Self::Cmaple => CMAPLE,
      Self::Iqtree => IQTREE,
      Self::Fasttree => FASTTREE,
      Self::RaxmlNg => RAXMLNG,
      Self::Raxml8 => RAXML8,
      Self::Veryfasttree => VERYFASTTREE,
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

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum ThreadKind {
  Single,
  Openmp,
  Pthreads,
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

#[cfg(tt_raxmlng)]
const RAXMLNG: Option<Entry> = Some(Entry {
  build: tt_raxmlng_build,
  free_result: tt_raxmlng_free_result,
});

#[cfg(not(tt_raxmlng))]
const RAXMLNG: Option<Entry> = None;

#[cfg(tt_raxml8)]
const RAXML8: Option<Entry> = Some(Entry {
  build: tt_raxml8_build,
  free_result: tt_raxml8_free_result,
});

#[cfg(not(tt_raxml8))]
const RAXML8: Option<Entry> = None;

#[cfg(tt_veryfasttree)]
const VERYFASTTREE: Option<Entry> = Some(Entry {
  build: tt_veryfasttree_build,
  free_result: tt_veryfasttree_free_result,
});

#[cfg(not(tt_veryfasttree))]
const VERYFASTTREE: Option<Entry> = None;

const fn openmp_kind(linked: bool) -> ThreadKind {
  if linked { ThreadKind::Openmp } else { ThreadKind::Single }
}

const fn pthreads_kind(linked: bool) -> ThreadKind {
  if linked {
    ThreadKind::Pthreads
  } else {
    ThreadKind::Single
  }
}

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
