#[cfg(test)]
mod tests {
  use crate::library::{BuildErrorKind, Entry, Library};
  use crate::worker::run;
  use crossbeam_channel::bounded;
  use helpers::{CancelOnRequest, ENTERED, ORDER, RELEASED, blocking_build, free_nothing, request};
  use pretty_assertions::assert_eq;
  use std::sync::Arc;
  use std::sync::atomic::{AtomicBool, Ordering};
  use std::thread;

  #[test]
  fn test_worker_cancel_of_a_running_build_returns_after_the_library_returns() {
    let cancel = Arc::new(AtomicBool::new(false));
    let (observed, seen) = bounded(1);
    let callbacks = CancelOnRequest {
      cancel: Arc::clone(&cancel),
      observed,
    };
    let entry = Entry {
      build: blocking_build,
      free_result: free_nothing,
    };
    let caller = thread::spawn(move || {
      let result = run(Library::Iqtree, entry, request(), &callbacks);
      ORDER.lock().push("caller returned");
      result.map(|_| ()).map_err(|error| error.kind)
    });
    ENTERED.1.recv().unwrap();
    cancel.store(true, Ordering::Relaxed);
    seen.recv().unwrap();
    RELEASED.0.send(()).unwrap();
    let result = caller.join().unwrap();
    assert_eq!(
      (
        Err(BuildErrorKind::Cancelled),
        vec!["library returned", "caller returned"]
      ),
      (result, ORDER.lock().clone())
    );
  }

  mod helpers {
    use crate::ffi::{BuildRequest, BuildResult, STATUS_CANCELLED, Status};
    use crate::library::{Callbacks, LogLevel, Request};
    use crossbeam_channel::{Receiver, Sender, bounded};
    use parking_lot::Mutex;
    use std::sync::atomic::{AtomicBool, Ordering};
    use std::sync::{Arc, LazyLock};

    pub(super) static ENTERED: LazyLock<(Sender<()>, Receiver<()>)> = LazyLock::new(|| bounded(1));
    pub(super) static RELEASED: LazyLock<(Sender<()>, Receiver<()>)> = LazyLock::new(|| bounded(1));
    pub(super) static ORDER: Mutex<Vec<&str>> = Mutex::new(Vec::new());

    pub(super) extern "C" fn blocking_build(_: *const BuildRequest, _: *mut BuildResult) -> Status {
      ENTERED.0.send(()).unwrap();
      RELEASED.1.recv().unwrap();
      ORDER.lock().push("library returned");
      STATUS_CANCELLED
    }

    pub(super) extern "C" fn free_nothing(_: *mut BuildResult) {}

    pub(super) fn request() -> Request {
      Request {
        names: vec![],
        sequences: vec![],
        model: String::new(),
        options: vec![],
        seed: 1,
        threads: 1,
      }
    }

    pub(super) struct CancelOnRequest {
      pub(super) cancel: Arc<AtomicBool>,
      pub(super) observed: Sender<()>,
    }

    impl Callbacks for CancelOnRequest {
      fn log(&self, _: LogLevel, _: &str) {}

      fn progress(&self, _: f64) {}

      fn is_cancelled(&self) -> bool {
        let cancelled = self.cancel.load(Ordering::Relaxed);
        if cancelled && self.observed.is_empty() {
          self.observed.send(()).unwrap();
        }
        cancelled
      }
    }
  }
}
