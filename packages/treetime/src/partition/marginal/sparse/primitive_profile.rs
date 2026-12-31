//! Lightweight exclusive-time and work-count profiler for sparse likelihood and SPR primitives.
//!
//! In non-test builds every hook compiles to a direct call with zero overhead. In test builds, hooks check a
//! thread-local mode initialized from `SPR_PRIMITIVES` (`summary` or `detail`) and emit tab-separated rows consumed
//! by `dev/bench/sparse_primitives.py`.

#[cfg(test)]
use std::cell::{Cell, RefCell};
#[cfg(test)]
use std::collections::BTreeMap;
#[cfg(test)]
use std::time::Instant;

#[cfg(test)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Mode {
  Off,
  Summary,
  Detail,
}

#[cfg(test)]
#[derive(Clone, Copy, Debug, Default)]
struct Bucket {
  calls: usize,
  units: usize,
  elapsed_ns: u128,
}

#[cfg(test)]
#[derive(Clone, Copy, Debug)]
struct Frame {
  kind: &'static str,
  arity: usize,
  operation: &'static str,
  resumed: Instant,
}

#[cfg(test)]
#[derive(Default)]
struct ProfilerState {
  active: bool,
  mode: Option<Mode>,
  kind: &'static str,
  arity: usize,
  stack: Vec<Frame>,
  buckets: BTreeMap<(&'static str, usize, &'static str), Bucket>,
}

#[cfg(test)]
impl ProfilerState {
  fn mode(&mut self) -> Mode {
    if let Some(mode) = self.mode {
      return mode;
    }
    let mode = match std::env::var("SPR_PRIMITIVES").ok().as_deref() {
      Some("summary") => Mode::Summary,
      Some("detail") => Mode::Detail,
      _ => Mode::Off,
    };
    self.mode = Some(mode);
    mode
  }

  fn push(&mut self, operation: &'static str, units: usize) {
    let now = Instant::now();
    if let Some(top) = self.stack.last() {
      let dt = now.duration_since(top.resumed).as_nanos();
      let entry = self
        .buckets
        .entry((top.kind, top.arity, top.operation))
        .or_default();
      entry.elapsed_ns += dt;
    }
    let kind = if self.kind.is_empty() { "other" } else { self.kind };
    let arity = self.arity;
    let entry = self.buckets.entry((kind, arity, operation)).or_default();
    entry.calls += 1;
    entry.units += units;
    self.stack.push(Frame {
      kind,
      arity,
      operation,
      resumed: now,
    });
  }

  fn pop(&mut self) {
    let now = Instant::now();
    if let Some(frame) = self.stack.pop() {
      let dt = now.duration_since(frame.resumed).as_nanos();
      let entry = self
        .buckets
        .entry((frame.kind, frame.arity, frame.operation))
        .or_default();
      entry.elapsed_ns += dt;
    }
    if let Some(top) = self.stack.last_mut() {
      top.resumed = now;
    }
  }
}

#[cfg(test)]
thread_local! {
  static ACTIVE: Cell<u8> = const { Cell::new(0) };
  static STATE: RefCell<ProfilerState> = RefCell::new(ProfilerState::default());
}

#[cfg(test)]
fn active_level() -> u8 {
  ACTIVE.with(Cell::get)
}

/// Runs `run` on the current thread with primitive profiling enabled if `SPR_PRIMITIVES=summary|detail` is set.
#[inline]
pub(crate) fn run_profiled_same_thread<T>(run: impl FnOnce() -> T) -> T {
  #[cfg(test)]
  {
    let mode = STATE.with(|s| s.borrow_mut().mode());
    if mode != Mode::Off {
      let level = match mode {
        Mode::Off => 0,
        Mode::Summary => 1,
        Mode::Detail => 2,
      };
      STATE.with(|s| {
        let mut state = s.borrow_mut();
        state.active = true;
        state.kind = "other";
        state.arity = 0;
        state.stack.clear();
        state.buckets.clear();
      });
      ACTIVE.with(|a| a.set(level));
      let result = scope("Other", 1, run);
      ACTIVE.with(|a| a.set(0));
      STATE.with(|s| {
        let mut state = s.borrow_mut();
        state.active = false;
        eprintln!("primitive\tkind\tarity\toperation\tcalls\tunits\telapsed");
        for ((kind, arity, operation), bucket) in &state.buckets {
          eprintln!(
            "primitive\t{kind}\t{arity}\t{operation}\t{}\t{}\t{}",
            bucket.calls, bucket.units, bucket.elapsed_ns
          );
        }
        state.buckets.clear();
        state.stack.clear();
      });
      return result;
    }
  }
  run()
}

/// Runs `run` with primitive profiling enabled if `SPR_PRIMITIVES=summary|detail` is set, and prints the TSV report
/// on exit. Uses a 1-thread Rayon pool when profiling is active so Rayon tasks share the same thread-local stack.
#[cfg(test)]
pub(crate) fn run_profiled<T: Send>(run: impl FnOnce() -> T + Send) -> T {
  let mode = STATE.with(|s| s.borrow_mut().mode());
  if mode == Mode::Off {
    return run();
  }
  if let Ok(pool) = rayon::ThreadPoolBuilder::new().num_threads(1).build() {
    pool.install(|| run_profiled_same_thread(run))
  } else {
    run_profiled_same_thread(run)
  }
}

/// Sets the active caller kind and operand arity for nested primitive scopes.
#[inline]
pub(crate) fn with_context<T>(kind: &'static str, arity: usize, run: impl FnOnce() -> T) -> T {
  let _ = (kind, arity);
  #[cfg(test)]
  if active_level() > 0 {
    struct Restore(&'static str, usize);
    impl Drop for Restore {
      fn drop(&mut self) {
        STATE.with(|s| {
          let mut state = s.borrow_mut();
          state.kind = self.0;
          state.arity = self.1;
        });
      }
    }
    let prev = STATE.with(|s| {
      let mut state = s.borrow_mut();
      let prev = (state.kind, state.arity);
      state.kind = kind;
      state.arity = arity;
      prev
    });
    let _restore = Restore(prev.0, prev.1);
    return run();
  }
  run()
}

/// Records an exclusive-time scope active in both `summary` and `detail` modes.
#[inline]
pub(crate) fn scope<T>(operation: &'static str, units: usize, run: impl FnOnce() -> T) -> T {
  let _ = (operation, units);
  #[cfg(test)]
  if active_level() >= 1 {
    struct Pop;
    impl Drop for Pop {
      fn drop(&mut self) {
        STATE.with(|s| s.borrow_mut().pop());
      }
    }
    STATE.with(|s| s.borrow_mut().push(operation, units));
    let _pop = Pop;
    return run();
  }
  run()
}

/// Records an exclusive-time scope active only in `detail` mode.
#[inline]
pub(crate) fn detail_scope<T>(operation: &'static str, units: usize, run: impl FnOnce() -> T) -> T {
  let _ = (operation, units);
  #[cfg(test)]
  if active_level() >= 2 {
    struct Pop;
    impl Drop for Pop {
      fn drop(&mut self) {
        STATE.with(|s| s.borrow_mut().pop());
      }
    }
    STATE.with(|s| s.borrow_mut().push(operation, units));
    let _pop = Pop;
    return run();
  }
  run()
}

/// Adds extra units to the currently running scope (when profiling is active).
#[inline]
pub(crate) fn add_units(units: usize) {
  let _ = units;
  #[cfg(test)]
  if active_level() >= 1 {
    STATE.with(|s| {
      let mut state = s.borrow_mut();
      if let Some(top) = state.stack.last().copied()
        && let Some(entry) = state.buckets.get_mut(&(top.kind, top.arity, top.operation))
      {
        entry.units += units;
      }
    });
  }
}
