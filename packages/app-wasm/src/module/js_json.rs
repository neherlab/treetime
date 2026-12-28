use app_wasm::error::{ErrorCode, ErrorResponse};
use app_wasm::json_call::{json_call, json_request, json_response, json_text};
use deser::Serialize;
use deser::de::DeserializeOwned;
use eyre::Report;
use js_sys::JSON;
use treetime_utils::make_report;
use wasm_bindgen::{JsError, JsValue};

pub fn call<Request: DeserializeOwned, Response: Serialize>(
  request: &JsValue,
  fallback: ErrorCode,
  operation: impl FnOnce(Request) -> Result<Response, Report>,
) -> Result<JsValue, JsValue> {
  reply(request_text(request).and_then(|text| json_call(&text, fallback, operation)))
}

pub fn respond<Response: Serialize>(
  response: Result<Response, Report>,
  fallback: ErrorCode,
) -> Result<JsValue, JsValue> {
  reply(json_response(response, fallback))
}

pub fn request<Request: DeserializeOwned>(request: &JsValue) -> Result<Request, ErrorResponse> {
  json_request(&request_text(request)?)
}

pub fn value<T: Serialize>(value: &T) -> Result<JsValue, ErrorResponse> {
  json_text(value)
    .and_then(|text| {
      JSON::parse(&text).map_err(|err| make_report!("When reading the reply of the web module: {err:?}"))
    })
    .map_err(|report| ErrorResponse::from_report(&report, ErrorCode::Internal))
}

pub fn error_value(error: &ErrorResponse) -> JsValue {
  value(error).unwrap_or_else(|failure| JsError::new(&format!("{}: {}", error.message, failure.message)).into())
}

pub fn internal_error(report: &Report) -> JsValue {
  error_value(&ErrorResponse::from_report(report, ErrorCode::Internal))
}

fn reply(text: Result<String, ErrorResponse>) -> Result<JsValue, JsValue> {
  let text = text.map_err(|error| error_value(&error))?;
  JSON::parse(&text).map_err(|err| internal_error(&make_report!("When reading the reply of the web module: {err:?}")))
}

fn request_text(request: &JsValue) -> Result<String, ErrorResponse> {
  JSON::stringify(request)
    .map_err(|err| make_report!("the request of the web module is no JSON value: {err:?}"))
    .and_then(|text| {
      text
        .as_string()
        .ok_or_else(|| make_report!("the request of the web module is no JSON value"))
    })
    .map_err(|report| ErrorResponse::from_report(&report, ErrorCode::Internal))
}
