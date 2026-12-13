#![expect(
  unsafe_code,
  reason = "calls the functions of tt_build.h, whose callbacks read the context pointer and the strings of the archive"
)]

#[cfg(any(tt_cmaple_omp, tt_iqtree_omp, tt_fasttree_omp, tt_veryfasttree_omp))]
use crate::ffi::omp_get_num_procs;
use crate::ffi::{
  BuildRequest, BuildResult, FreeResultFn, LOG_DEBUG, LOG_ERROR, LOG_INFO, LOG_WARNING, RawLogLevel, STATUS_CANCELLED,
  STATUS_INVALID_INPUT, STATUS_INVALID_PARAMETERS, STATUS_OK, STATUS_OUT_OF_MEMORY, Status, Str,
};
use crate::library::{BuildError, BuildErrorKind, Built, Entry, Library, LogLevel, Request, ThreadKind};
use std::ffi::{c_char, c_void};
use std::ptr;
use std::slice;
use std::sync::atomic::{AtomicU64, Ordering};
use std::thread;

const PROGRESS_STEP: f64 = 0.01;
const NO_PROGRESS: f64 = -1.0;

pub(crate) trait Bridge: Sync {
  fn log(&self, level: LogLevel, line: String);
  fn progress(&self, fraction: f64);
  fn is_cancelled(&self) -> bool;
}

pub(crate) fn call<B: Bridge>(
  library: Library,
  entry: Entry,
  request: &Request,
  bridge: &B,
) -> Result<Built, BuildError> {
  let Request {
    names,
    sequences,
    model,
    options,
    seed,
    threads,
  } = request;
  if names.len() != sequences.len() {
    return Err(BuildError::new(
      library,
      BuildErrorKind::InvalidInput,
      format!(
        "the request has {} names and {} sequences",
        names.len(),
        sequences.len()
      ),
    ));
  }
  if let Some(range) = library.seed_range()
    && !range.contains(seed)
  {
    return Err(BuildError::new(
      library,
      BuildErrorKind::InvalidParameters,
      format!("the seed must be from {} to {}, got {seed}", range.start(), range.end()),
    ));
  }
  let threads = (*threads).clamp(1, max_threads(library));
  let names: Vec<Str> = names.iter().map(|name| Str::of(name)).collect();
  let sequences: Vec<Str> = sequences.iter().map(|sequence| Str::of(sequence)).collect();
  let options: Vec<Str> = options.iter().map(|option| Str::of(option)).collect();
  let raw = BuildRequest {
    num_sequences: names.len(),
    names: names.as_ptr(),
    sequences: sequences.as_ptr(),
    model: Str::of(model),
    num_options: options.len(),
    options: options.as_ptr(),
    seed: *seed,
    num_threads: threads,
    ctx: ptr::from_ref(bridge).cast_mut().cast(),
    log: Some(log_line::<B>),
    progress: Some(report_progress::<B>),
    is_cancelled: Some(is_cancelled::<B>),
  };
  let mut result = OwnedResult {
    result: BuildResult::EMPTY,
    free: entry.free_result,
  };
  // SAFETY: `entry` holds the functions of an archive that implements tt_build.h; `raw` and the buffers that it
  // points to (`names`, `sequences`, `options`, `model`, `bridge`) live until the call returns, and `names` and
  // `sequences` have the length `num_sequences`.
  let status = unsafe { (entry.build)(&raw const raw, &raw mut result.result) };
  result.outcome(library, status, threads)
}

fn max_threads(library: Library) -> u32 {
  match library.thread_kind() {
    ThreadKind::Single => 1,
    ThreadKind::Openmp => openmp_processors(),
    ThreadKind::Pthreads => hardware_threads(),
  }
}

fn hardware_threads() -> u32 {
  thread::available_parallelism().map_or(1, |threads| u32::try_from(threads.get()).unwrap_or(u32::MAX))
}

#[cfg(any(tt_cmaple_omp, tt_iqtree_omp, tt_fasttree_omp, tt_veryfasttree_omp))]
fn openmp_processors() -> u32 {
  // SAFETY: omp_get_num_procs() of the OpenMP runtime takes no arguments and only reads the processor count.
  let processors = unsafe { omp_get_num_procs() };
  u32::try_from(processors).map_or(1, |processors| processors.max(1))
}

#[cfg(not(any(tt_cmaple_omp, tt_iqtree_omp, tt_fasttree_omp, tt_veryfasttree_omp)))]
const fn openmp_processors() -> u32 {
  1
}

pub(crate) struct ProgressGate {
  last: AtomicU64,
}

impl ProgressGate {
  pub(crate) const fn new() -> Self {
    Self {
      last: AtomicU64::new(NO_PROGRESS.to_bits()),
    }
  }

  pub(crate) fn admit(&self, fraction: f64) -> bool {
    let last = f64::from_bits(self.last.load(Ordering::Relaxed));
    let due = fraction - last >= PROGRESS_STEP || (fraction >= 1.0 && last < 1.0);
    if due {
      self.last.store(fraction.to_bits(), Ordering::Relaxed);
    }
    due
  }
}

struct OwnedResult {
  result: BuildResult,
  free: FreeResultFn,
}

impl OwnedResult {
  fn outcome(&self, library: Library, status: Status, threads: u32) -> Result<Built, BuildError> {
    let message = String::from_utf8_lossy(self.bytes(self.result.message)).into_owned();
    let kind = match status {
      STATUS_OK => return self.built(library, threads),
      STATUS_INVALID_INPUT => BuildErrorKind::InvalidInput,
      STATUS_INVALID_PARAMETERS => BuildErrorKind::InvalidParameters,
      STATUS_CANCELLED => BuildErrorKind::Cancelled,
      STATUS_OUT_OF_MEMORY => BuildErrorKind::OutOfMemory,
      _ => BuildErrorKind::Internal,
    };
    Err(BuildError::new(library, kind, message))
  }

  fn built(&self, library: Library, threads: u32) -> Result<Built, BuildError> {
    let newick = String::from_utf8(self.bytes(self.result.newick).to_vec()).map_err(|error| {
      BuildError::new(
        library,
        BuildErrorKind::Internal,
        format!("the tree is not valid UTF-8: {error}"),
      )
    })?;
    if newick.is_empty() {
      return Err(BuildError::new(
        library,
        BuildErrorKind::Internal,
        String::from("the library reported success without a tree"),
      ));
    }
    let version = String::from_utf8_lossy(self.bytes(self.result.version)).into_owned();
    Ok(Built {
      newick,
      version,
      threads,
    })
  }

  fn bytes(&self, text: Str) -> &[u8] {
    // SAFETY: the archive keeps the buffers of `self.result` valid until `free_result`, which runs only when `self`
    // drops, after this borrow ends.
    unsafe { raw_bytes(text.ptr, text.len) }
  }
}

impl Drop for OwnedResult {
  fn drop(&mut self) {
    // SAFETY: `self.result` is empty or filled by the build function of the archive that `self.free` belongs to,
    // and tt_build.h allows both.
    unsafe { (self.free)(&raw mut self.result) };
  }
}

unsafe fn raw_bytes<'a>(ptr: *const c_char, len: usize) -> &'a [u8] {
  if ptr.is_null() || len == 0 {
    return &[];
  }
  // SAFETY: the caller guarantees that `ptr` points to `len` readable bytes for the lifetime `'a`.
  unsafe { slice::from_raw_parts(ptr.cast::<u8>(), len) }
}

unsafe fn bridge_of<'a, B: Bridge>(ctx: *mut c_void) -> &'a B {
  // SAFETY: `ctx` is the pointer to the bridge that `call()` passed in the request, which outlives the call.
  unsafe { &*ctx.cast_const().cast::<B>() }
}

unsafe extern "C" fn log_line<B: Bridge>(ctx: *mut c_void, level: RawLogLevel, msg: *const c_char, len: usize) {
  // SAFETY: the archive passes the `ctx` of the request.
  let bridge = unsafe { bridge_of::<B>(ctx) };
  // SAFETY: the archive passes a message of `len` bytes that stays valid during the callback.
  let line = String::from_utf8_lossy(unsafe { raw_bytes(msg, len) }).into_owned();
  bridge.log(log_level(level), line);
}

unsafe extern "C" fn report_progress<B: Bridge>(ctx: *mut c_void, fraction: f64) {
  // SAFETY: the archive passes the `ctx` of the request.
  let bridge = unsafe { bridge_of::<B>(ctx) };
  bridge.progress(fraction);
}

unsafe extern "C" fn is_cancelled<B: Bridge>(ctx: *mut c_void) -> i32 {
  // SAFETY: the archive passes the `ctx` of the request.
  let bridge = unsafe { bridge_of::<B>(ctx) };
  i32::from(bridge.is_cancelled())
}

const fn log_level(level: RawLogLevel) -> LogLevel {
  match level {
    LOG_ERROR => LogLevel::Error,
    LOG_WARNING => LogLevel::Warning,
    LOG_DEBUG => LogLevel::Debug,
    LOG_INFO => LogLevel::Info,
    _ => LogLevel::Info,
  }
}
