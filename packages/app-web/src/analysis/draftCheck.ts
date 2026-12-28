import type { CheckConfigRequest, InputFacts, SparseConfig, WebCommand } from "@neherlab/app-contracts";

export function checkRequest(
  command: WebCommand,
  config: SparseConfig,
  facts: InputFacts | undefined,
): CheckConfigRequest {
  const text = JSON.stringify(config);

  return facts === undefined ? { command, text } : { command, text, input_facts: facts };
}
