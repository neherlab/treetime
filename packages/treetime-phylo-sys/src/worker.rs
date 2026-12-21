use crate::call::{Bridge, ProgressGate, call};
use crate::library::{BuildError, BuildErrorKind, Built, Callbacks, Entry, Library, LogLevel, Request};
use crossbeam_channel::{Receiver, RecvTimeoutError, Sender, TrySendError, bounded};
use parking_lot::Mutex;
use std::io;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicU8, Ordering};
use std::thread::Builder;
use std::time::Duration;

const WAIT_SLICE: Duration = Duration::from_millis(100);
const THREAD_NAME: &str = "tree-build-libraries";
const THREAD_STACK_BYTES: usize = 64 << 20;
const WAITING_BUILDS: usize = 64;
const EVENT_QUEUE: usize = 1024;
const QUEUED: u8 = 0;
const RUNNING: u8 = 1;
const WITHDRAWN: u8 = 2;

static JOBS: Mutex<Option<Sender<Job>>> = Mutex::new(None);

pub(crate) fn run(
  library: Library,
  entry: Entry,
  request: Request,
  callbacks: &dyn Callbacks,
) -> Result<Built, BuildError> {
  if callbacks.is_cancelled() {
    return Err(cancelled(library));
  }
  let control = Arc::new(JobControl::new());
  let (events, received) = bounded(EVENT_QUEUE);
  submit(Job {
    library,
    entry,
    request,
    control: Arc::clone(&control),
    events,
  })?;
  wait(library, &control, &received, callbacks)
}

fn wait(
  library: Library,
  control: &JobControl,
  received: &Receiver<Event>,
  callbacks: &dyn Callbacks,
) -> Result<Built, BuildError> {
  loop {
    if callbacks.is_cancelled() {
      control.stop();
      if control.withdraw() {
        return Err(cancelled(library));
      }
    }
    match received.recv_timeout(WAIT_SLICE) {
      Ok(Event::Log(level, line)) => callbacks.log(level, &line),
      Ok(Event::Progress(fraction)) => callbacks.progress(fraction),
      Ok(Event::Done(result)) => return result,
      Err(RecvTimeoutError::Timeout) => {},
      Err(RecvTimeoutError::Disconnected) => {
        return Err(BuildError::new(
          library,
          BuildErrorKind::Internal,
          String::from("the thread that runs the tree-building libraries ended during the build"),
        ));
      },
    }
  }
}

fn cancelled(library: Library) -> BuildError {
  BuildError::new(library, BuildErrorKind::Cancelled, String::new())
}

fn submit(job: Job) -> Result<(), BuildError> {
  let library = job.library;
  let mut jobs = JOBS.lock();
  let job = match jobs.as_ref() {
    Some(sender) => match sender.try_send(job) {
      Ok(()) => return Ok(()),
      Err(TrySendError::Full(_)) => {
        return Err(BuildError::new(
          library,
          BuildErrorKind::Internal,
          format!("{WAITING_BUILDS} tree builds already wait for the tree-building libraries"),
        ));
      },
      Err(TrySendError::Disconnected(job)) => job,
    },
    None => job,
  };
  let sender = start_worker().map_err(|error| {
    BuildError::new(
      library,
      BuildErrorKind::Internal,
      format!("TreeTime could not start the thread that runs the tree-building libraries: {error}"),
    )
  })?;
  sender.try_send(job).map_err(|error| {
    BuildError::new(
      library,
      BuildErrorKind::Internal,
      format!("TreeTime could not hand the build to the thread that runs the tree-building libraries: {error}"),
    )
  })?;
  *jobs = Some(sender);
  Ok(())
}

#[cfg_attr(
  dylint_lib = "custom",
  expect(
    spawn_handle_dropped,
    reason = "The worker serves all jobs for the life of the process. Each caller detects worker exit through its event channel"
  )
)]
fn start_worker() -> Result<Sender<Job>, io::Error> {
  let (sender, jobs) = bounded::<Job>(WAITING_BUILDS);
  Builder::new()
    .name(String::from(THREAD_NAME))
    .stack_size(THREAD_STACK_BYTES)
    .spawn(move || {
      jobs.iter().filter(|job| job.control.start()).for_each(Job::run);
    })?;
  Ok(sender)
}

struct Job {
  library: Library,
  entry: Entry,
  request: Request,
  control: Arc<JobControl>,
  events: Sender<Event>,
}

impl Job {
  fn run(self) {
    let Self {
      library,
      entry,
      request,
      control,
      events,
    } = self;
    let bridge = EventBridge {
      events,
      control,
      progress: ProgressGate::new(),
    };
    let result = call(library, entry, &request, &bridge);
    bridge.send(Event::Done(result));
  }
}

struct EventBridge {
  events: Sender<Event>,
  control: Arc<JobControl>,
  progress: ProgressGate,
}

impl EventBridge {
  fn send(&self, event: Event) {
    if self.events.send(event).is_err() {
      self.control.stop();
    }
  }
}

impl Bridge for EventBridge {
  fn log(&self, level: LogLevel, line: String) {
    self.send(Event::Log(level, line));
  }

  fn progress(&self, fraction: f64) {
    if self.progress.admit(fraction) {
      self.send(Event::Progress(fraction));
    }
  }

  fn is_cancelled(&self) -> bool {
    self.control.is_stopped()
  }
}

struct JobControl {
  state: AtomicU8,
  stop: AtomicBool,
}

impl JobControl {
  const fn new() -> Self {
    Self {
      state: AtomicU8::new(QUEUED),
      stop: AtomicBool::new(false),
    }
  }

  fn start(&self) -> bool {
    self
      .state
      .compare_exchange(QUEUED, RUNNING, Ordering::AcqRel, Ordering::Acquire)
      .is_ok()
  }

  fn withdraw(&self) -> bool {
    self
      .state
      .compare_exchange(QUEUED, WITHDRAWN, Ordering::AcqRel, Ordering::Acquire)
      .is_ok()
  }

  fn stop(&self) {
    self.stop.store(true, Ordering::Relaxed);
  }

  fn is_stopped(&self) -> bool {
    self.stop.load(Ordering::Relaxed)
  }
}

enum Event {
  Log(LogLevel, String),
  Progress(f64),
  Done(Result<Built, BuildError>),
}
