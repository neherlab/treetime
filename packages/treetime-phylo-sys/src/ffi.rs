#[cfg(any(tt_cmaple_omp, tt_iqtree_omp, tt_fasttree_omp, tt_veryfasttree_omp))]
use std::ffi::c_int;
use std::ffi::{c_char, c_void};
use std::ptr;

pub(crate) const STATUS_OK: Status = 0;
pub(crate) const STATUS_INVALID_INPUT: Status = 1;
pub(crate) const STATUS_INVALID_PARAMETERS: Status = 2;
pub(crate) const STATUS_CANCELLED: Status = 3;
pub(crate) const STATUS_OUT_OF_MEMORY: Status = 4;
pub(crate) const LOG_ERROR: RawLogLevel = 0;

pub(crate) const LOG_WARNING: RawLogLevel = 1;
pub(crate) const LOG_INFO: RawLogLevel = 2;
pub(crate) const LOG_DEBUG: RawLogLevel = 3;
pub(crate) type BuildFn = unsafe extern "C" fn(request: *const BuildRequest, result: *mut BuildResult) -> Status;
pub(crate) type Status = i32;

#[repr(C)]
pub(crate) struct BuildRequest {
  pub(crate) num_sequences: usize,
  pub(crate) names: *const Str,
  pub(crate) sequences: *const Str,
  pub(crate) model: Str,
  pub(crate) num_options: usize,
  pub(crate) options: *const Str,
  pub(crate) seed: u64,
  pub(crate) num_threads: u32,
  pub(crate) ctx: *mut c_void,
  pub(crate) log: Option<LogFn>,
  pub(crate) progress: Option<ProgressFn>,
  pub(crate) is_cancelled: Option<IsCancelledFn>,
}

pub(crate) type LogFn = unsafe extern "C" fn(ctx: *mut c_void, level: RawLogLevel, msg: *const c_char, len: usize);

pub(crate) type RawLogLevel = i32;
pub(crate) type ProgressFn = unsafe extern "C" fn(ctx: *mut c_void, fraction: f64);
pub(crate) type IsCancelledFn = unsafe extern "C" fn(ctx: *mut c_void) -> i32;

pub(crate) type FreeResultFn = unsafe extern "C" fn(result: *mut BuildResult);

#[repr(C)]
pub(crate) struct BuildResult {
  pub(crate) newick: Str,
  pub(crate) version: Str,
  pub(crate) message: Str,
  pub(crate) internal: *mut c_void,
}

impl BuildResult {
  pub(crate) const EMPTY: Self = Self {
    newick: Str::EMPTY,
    version: Str::EMPTY,
    message: Str::EMPTY,
    internal: ptr::null_mut(),
  };
}

#[repr(C)]
#[derive(Clone, Copy)]
pub(crate) struct Str {
  pub(crate) ptr: *const c_char,
  pub(crate) len: usize,
}
impl Str {
  pub(crate) const EMPTY: Self = Self {
    ptr: ptr::null(),
    len: 0,
  };

  pub(crate) const fn of(text: &str) -> Self {
    Self {
      ptr: text.as_ptr().cast(),
      len: text.len(),
    }
  }
}

#[cfg(tt_cmaple)]
#[expect(
  unsafe_code,
  reason = "declares the functions of tt_build.h that the archive defines"
)]
unsafe extern "C" {
  pub(crate) fn tt_cmaple_build(request: *const BuildRequest, result: *mut BuildResult) -> Status;
  pub(crate) fn tt_cmaple_free_result(result: *mut BuildResult);
}

#[cfg(tt_iqtree)]
#[expect(
  unsafe_code,
  reason = "declares the functions of tt_build.h that the archive defines"
)]
unsafe extern "C" {
  pub(crate) fn tt_iqtree_build(request: *const BuildRequest, result: *mut BuildResult) -> Status;
  pub(crate) fn tt_iqtree_free_result(result: *mut BuildResult);
}

#[cfg(tt_fasttree)]
#[expect(
  unsafe_code,
  reason = "declares the functions of tt_build.h that the archive defines"
)]
unsafe extern "C" {
  pub(crate) fn tt_fasttree_build(request: *const BuildRequest, result: *mut BuildResult) -> Status;
  pub(crate) fn tt_fasttree_free_result(result: *mut BuildResult);
}

#[cfg(tt_raxmlng)]
#[expect(
  unsafe_code,
  reason = "declares the functions of tt_build.h that the archive defines"
)]
unsafe extern "C" {
  pub(crate) fn tt_raxmlng_build(request: *const BuildRequest, result: *mut BuildResult) -> Status;
  pub(crate) fn tt_raxmlng_free_result(result: *mut BuildResult);
}

#[cfg(tt_raxml8)]
#[expect(
  unsafe_code,
  reason = "declares the functions of tt_build.h that the archive defines"
)]
unsafe extern "C" {
  pub(crate) fn tt_raxml8_build(request: *const BuildRequest, result: *mut BuildResult) -> Status;
  pub(crate) fn tt_raxml8_free_result(result: *mut BuildResult);
}

#[cfg(tt_veryfasttree)]
#[expect(
  unsafe_code,
  reason = "declares the functions of tt_build.h that the archive defines"
)]
unsafe extern "C" {
  pub(crate) fn tt_veryfasttree_build(request: *const BuildRequest, result: *mut BuildResult) -> Status;
  pub(crate) fn tt_veryfasttree_free_result(result: *mut BuildResult);
}

#[cfg(any(tt_cmaple_omp, tt_iqtree_omp, tt_fasttree_omp, tt_veryfasttree_omp))]
#[expect(
  unsafe_code,
  reason = "declares the function of the OpenMP runtime that reports the processor count"
)]
unsafe extern "C" {
  pub(crate) fn omp_get_num_procs() -> c_int;
}
