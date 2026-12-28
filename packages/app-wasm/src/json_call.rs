use crate::error::{ErrorCode, ErrorResponse};
use deser::Serialize;
use deser::de::DeserializeOwned;
use eyre::{Report, WrapErr};
use treetime_utils::io::json::{JsonPretty, json_read_str, json_write_str};

pub fn json_call<Request: DeserializeOwned, Response: Serialize>(
  request: &str,
  fallback: ErrorCode,
  operation: impl FnOnce(Request) -> Result<Response, Report>,
) -> Result<String, ErrorResponse> {
  json_response(operation(json_request(request)?), fallback)
}

pub fn json_request<Request: DeserializeOwned>(request: &str) -> Result<Request, ErrorResponse> {
  json_read_str(request)
    .wrap_err("When reading the request of the web module")
    .map_err(|report| ErrorResponse::from_report(&report, ErrorCode::Internal))
}

pub fn json_response<Response: Serialize>(
  response: Result<Response, Report>,
  fallback: ErrorCode,
) -> Result<String, ErrorResponse> {
  let response = response.map_err(|report| ErrorResponse::from_report(&report, fallback))?;
  json_text(&response).map_err(|report| ErrorResponse::from_report(&report, ErrorCode::Internal))
}

pub fn json_text<T: Serialize>(value: &T) -> Result<String, Report> {
  json_write_str(value, JsonPretty(false)).wrap_err("When writing the reply of the web module")
}
