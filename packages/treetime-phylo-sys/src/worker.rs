use crate::call::{Bridge, ProgressGate, call};
use crate::library::{BuildError, BuildErrorKind, Built, Callbacks, Entry, Library, LogLevel, Request};
use crossbeam_channel::{Receiver, SendError, Sender, TrySendError, bounded};
use parking_lot::Mutex;
use std::io;
use std::thread::Builder;

const THREAD_NAME: &str = "tree-build-libraries";
const THREAD_STACK_BYTES: usize = 64 << 20;
const WAITING_BUILDS: usize = 64;
const EVENT_QUEUE: usize = 1024;

static JOBS: Mutex<Option<Sender<Job>>> = Mutex::new(None);

pub(crate) fn run(
  library: Library,
  entry: Entry,
  request: Request,
  callbacks: &dyn Callbacks,
) -> Result<Built, BuildError> {
  let (events, received) = bounded(EVENT_QUEUE);
  submit(Job {
    library,
    entry,
    request,
    events,
  })?;
  wait(library, &received, callbacks)
}

fn wait(library: Library, received: &Receiver<Event>, callbacks: &dyn Callbacks) -> Result<Built, BuildError> {
  for event in received {
    match event {
      Event::Log(level, line) => callbacks.log(level, &line),
      Event::Progress(fraction) => callbacks.progress(fraction),
      Event::Done(result) => return result,
    }
  }
  Err(BuildError::new(
    library,
    BuildErrorKind::Internal,
    String::from("the thread that runs the tree-building libraries ended during the build"),
  ))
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
      jobs.iter().for_each(Job::run);
    })?;
  Ok(sender)
}

struct Job {
  library: Library,
  entry: Entry,
  request: Request,
  events: Sender<Event>,
}

impl Job {
  fn run(self) {
    let Self {
      library,
      entry,
      request,
      events,
    } = self;
    let bridge = EventBridge {
      events,
      progress: ProgressGate::new(),
    };
    let result = call(library, entry, &request, &bridge);
    bridge.send(Event::Done(result));
  }
}

struct EventBridge {
  events: Sender<Event>,
  progress: ProgressGate,
}

impl EventBridge {
  fn send(&self, event: Event) {
    let _unread_after_the_caller_unwound_while_waiting: Result<(), SendError<Event>> = self.events.send(event);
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
}

enum Event {
  Log(LogLevel, String),
  Progress(f64),
  Done(Result<Built, BuildError>),
}
