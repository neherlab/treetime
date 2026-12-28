use crate::module::js_json::{call, respond};
use app_wasm::check_config::{CheckConfigRequest, check_config};
use app_wasm::check_inputs::{CheckInputsRequest, check_inputs};
use app_wasm::error::ErrorCode;
use app_wasm::results::clades::{CladeRequest, clade_in_runs};
use app_wasm::results::compare::{CompareRunsRequest, compare_runs};
use app_wasm::results::outputs::FinishedRun;
use app_wasm::results::run_results::run_view;
use app_wasm::run::RunFolders;
use app_wasm::version::version_info;
use wasm_bindgen::JsValue;
use wasm_bindgen::prelude::wasm_bindgen;

#[wasm_bindgen(js_name = checkConfig, unchecked_return_type = "CheckConfigResponse")]
pub fn check_config_export(
  #[wasm_bindgen(unchecked_param_type = "CheckConfigRequest")] request: &JsValue,
) -> Result<JsValue, JsValue> {
  call(request, ErrorCode::InvalidConfig, |request: CheckConfigRequest| {
    Ok(check_config(&request))
  })
}

#[wasm_bindgen(js_name = checkInputs, unchecked_return_type = "InputFacts")]
pub fn check_inputs_export(
  #[wasm_bindgen(unchecked_param_type = "CheckInputsRequest")] request: &JsValue,
) -> Result<JsValue, JsValue> {
  call(request, ErrorCode::InvalidInput, |request: CheckInputsRequest| {
    check_inputs(&request, &RunFolders::of_module().inputs)
  })
}

#[wasm_bindgen(js_name = runResults, unchecked_return_type = "RunView")]
pub fn run_results_export(
  #[wasm_bindgen(unchecked_param_type = "FinishedRun")] request: &JsValue,
) -> Result<JsValue, JsValue> {
  call(request, ErrorCode::Internal, |run: FinishedRun| run_view(&run))
}

#[wasm_bindgen(js_name = compareRuns, unchecked_return_type = "RunComparison")]
pub fn compare_runs_export(
  #[wasm_bindgen(unchecked_param_type = "CompareRunsRequest")] request: &JsValue,
) -> Result<JsValue, JsValue> {
  call(request, ErrorCode::Internal, |request: CompareRunsRequest| {
    compare_runs(&request)
  })
}

#[wasm_bindgen(js_name = cladeInRuns, unchecked_return_type = "CladeInRuns")]
pub fn clade_in_runs_export(
  #[wasm_bindgen(unchecked_param_type = "CladeRequest")] request: &JsValue,
) -> Result<JsValue, JsValue> {
  call(request, ErrorCode::Internal, |request: CladeRequest| {
    clade_in_runs(&request)
  })
}

#[wasm_bindgen(js_name = versionInfo, unchecked_return_type = "VersionInfo")]
pub fn version_info_export() -> Result<JsValue, JsValue> {
  respond(Ok(version_info()), ErrorCode::Internal)
}
