use crate::module::js_json::{error_value, request, value};
use app_wasm::command::CommandOutcome;
use app_wasm::error::{ErrorCode, ErrorResponse};
use app_wasm::events::JobEvent;
use app_wasm::run::{RunFolders, RunRequest, run_web_command};
use eyre::Report;
use js_sys::{Function, Promise};
use log::error;
use wasm_bindgen::JsValue;
use wasm_bindgen::prelude::wasm_bindgen;

#[cfg(not(target_feature = "atomics"))]
use std::cell::RefCell;

#[cfg(target_feature = "atomics")]
use eyre::WrapErr;
#[cfg(target_feature = "atomics")]
use std::thread;
#[cfg(target_feature = "atomics")]
use tokio::sync::mpsc::{Sender, channel};
#[cfg(target_feature = "atomics")]
use treetime_utils::init::thread_pool::init_thread_pool;
#[cfg(target_feature = "atomics")]
use treetime_utils::make_report;
#[cfg(target_feature = "atomics")]
use wasm_bindgen_futures::future_to_promise;

#[cfg(target_feature = "atomics")]
const RUN_THREAD_NAME: &str = "treetime-run";

#[cfg(target_feature = "atomics")]
const RUN_MESSAGE_CAPACITY: usize = 256;

#[cfg(not(target_feature = "atomics"))]
thread_local! {
  static EVENT_SINK: RefCell<Option<Function>> = const { RefCell::new(None) };
}

#[cfg(not(target_feature = "atomics"))]
#[wasm_bindgen(js_name = runCommand, unchecked_return_type = "Promise<CommandOutcome>")]
pub fn run_command_export(
  #[wasm_bindgen(unchecked_param_type = "RunRequest")] request: &JsValue,
  #[wasm_bindgen(js_name = onEvent, unchecked_param_type = "(event: JobEvent) => void")] on_event: Function,
) -> Promise {
  let outcome = run_request(request).and_then(|request| {
    EVENT_SINK.with_borrow_mut(|sink| *sink = Some(on_event));
    let outcome = run(
      &request,
      |_| Ok(()),
      |event| {
        EVENT_SINK.with_borrow(|sink| match sink {
          Some(sink) => deliver_event(sink, &event),
          None => error!("An event of the run has no receiver on this thread"),
        });
      },
    );
    EVENT_SINK.with_borrow_mut(|sink| *sink = None);
    outcome
  });
  match settled(outcome) {
    Ok(outcome) => Promise::resolve(&outcome),
    Err(error) => Promise::reject(&error),
  }
}

#[cfg(target_feature = "atomics")]
#[wasm_bindgen(js_name = runCommand, unchecked_return_type = "Promise<CommandOutcome>")]
pub fn run_command_export(
  #[wasm_bindgen(unchecked_param_type = "RunRequest")] request: &JsValue,
  #[wasm_bindgen(js_name = onEvent, unchecked_param_type = "(event: JobEvent) => void")] on_event: Function,
) -> Promise {
  let request = match run_request(request) {
    Ok(request) => request,
    Err(error) => return Promise::reject(&error_value(&error)),
  };
  let (sender, mut receiver) = channel(RUN_MESSAGE_CAPACITY);
  if let Err(report) = thread::Builder::new()
    .name(RUN_THREAD_NAME.to_owned())
    .spawn(move || run_on_thread(&request, &sender))
    .wrap_err("When starting the run thread")
  {
    return Promise::reject(&error_value(&ErrorResponse::from_report(&report, ErrorCode::Internal)));
  }
  future_to_promise(async move {
    while let Some(message) = receiver.recv().await {
      match message {
        RunMessage::Event(event) => deliver_event(&on_event, &event),
        RunMessage::Done(outcome) => return settled(outcome),
      }
    }
    Err(error_value(&ErrorResponse::from_report(
      &make_report!("the run thread ended without an outcome"),
      ErrorCode::Internal,
    )))
  })
}

#[cfg(target_feature = "atomics")]
enum RunMessage {
  Event(JobEvent),
  Done(Result<CommandOutcome, ErrorResponse>),
}

#[cfg(target_feature = "atomics")]
fn run_on_thread(request: &RunRequest, sender: &Sender<RunMessage>) {
  let outcome = run(
    request,
    |threads| init_thread_pool(threads).wrap_err_with(|| format!("When starting {threads} threads for the run")),
    |event| send_run_message(sender, RunMessage::Event(event)),
  );
  send_run_message(sender, RunMessage::Done(outcome));
}

#[cfg(target_feature = "atomics")]
fn send_run_message(sender: &Sender<RunMessage>, message: RunMessage) {
  if sender.blocking_send(message).is_err() {
    error!("The run thread lost the receiver of its events");
  }
}

fn run_request(request_value: &JsValue) -> Result<RunRequest, ErrorResponse> {
  let run: RunRequest = request(request_value)?;
  run
    .threads()
    .map_err(|report| ErrorResponse::from_report(&report, ErrorCode::Internal))?;
  Ok(run)
}

fn run(
  request: &RunRequest,
  start: impl FnOnce(usize) -> Result<(), Report>,
  emit: impl Fn(JobEvent) + Send + Sync,
) -> Result<CommandOutcome, ErrorResponse> {
  let folders = RunFolders::of_module();
  start(request.jobs)
    .and_then(|()| folders.create_work())
    .map_err(|report| ErrorResponse::from_report(&report, ErrorCode::Internal))?;
  run_web_command(request, &folders, emit).map_err(|report| ErrorResponse::from_report(&report, ErrorCode::Execution))
}

fn settled(outcome: Result<CommandOutcome, ErrorResponse>) -> Result<JsValue, JsValue> {
  outcome
    .and_then(|outcome| value(&outcome))
    .map_err(|error| error_value(&error))
}

fn deliver_event(sink: &Function, event: &JobEvent) {
  let event = match value(event) {
    Ok(event) => event,
    Err(err) => {
      error!("When writing an event of the run: {}", err.message);
      return;
    },
  };
  if let Err(err) = sink.call1(&JsValue::UNDEFINED, &event) {
    error!("The event receiver of the run failed: {err:?}");
  }
}
