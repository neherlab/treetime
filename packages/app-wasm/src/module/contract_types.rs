use wasm_bindgen::prelude::wasm_bindgen;

#[wasm_bindgen(typescript_custom_section)]
const CONTRACT_TYPES: &str = r#"import type {
  CheckConfigRequest,
  CheckConfigResponse,
  CheckInputsRequest,
  CladeInRuns,
  CladeRequest,
  CommandOutcome,
  CompareRunsRequest,
  FinishedRun,
  InputFacts,
  JobEvent,
  RunComparison,
  RunRequest,
  RunView,
  VersionInfo,
} from "@neherlab/app-contracts";"#;
