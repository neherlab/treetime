use crate::call::{Bridge, ProgressGate, call};
use crate::library::{BuildError, BuildErrorKind, Built, Callbacks, Entry, Library, LogLevel, Request};
use parking_lot::Mutex;
use std::time::Duration;

const WAIT_SLICE: Duration = Duration::from_millis(100);

static LIBRARIES: Mutex<()> = Mutex::new(());

#[expect(
  clippy::needless_pass_by_value,
  reason = "takes the request as the thread path of worker.rs does, which moves it into its job"
)]
pub(crate) fn run(
  library: Library,
  entry: Entry,
  request: Request,
  callbacks: &dyn Callbacks,
) -> Result<Built, BuildError> {
  let _libraries = loop {
    if callbacks.is_cancelled() {
      return Err(BuildError::new(library, BuildErrorKind::Cancelled, String::new()));
    }
    if let Some(guard) = LIBRARIES.try_lock_for(WAIT_SLICE) {
      break guard;
    }
  };
  let bridge = DirectBridge {
    callbacks,
    progress: ProgressGate::new(),
  };
  call(library, entry, &request, &bridge)
}

struct DirectBridge<'a> {
  callbacks: &'a dyn Callbacks,
  progress: ProgressGate,
}

impl Bridge for DirectBridge<'_> {
  fn log(&self, level: LogLevel, line: String) {
    self.callbacks.log(level, &line);
  }

  fn progress(&self, fraction: f64) {
    if self.progress.admit(fraction) {
      self.callbacks.progress(fraction);
    }
  }

  fn is_cancelled(&self) -> bool {
    self.callbacks.is_cancelled()
  }
}
