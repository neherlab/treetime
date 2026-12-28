import { commandSettings } from "@neherlab/app-ui/settings/catalog";
import { defaultConfig } from "@neherlab/app-ui/settings/config";

import { inputFactsRequest, pathList } from "../inputs";

describe("inputs", () => {
  test("a path setting lists its non-empty paths", () => {
    expect([pathList("t.nwk"), pathList(["a.fasta", ""]), pathList(undefined), pathList("")]).toStrictEqual([
      ["t.nwk"],
      ["a.fasta"],
      [],
      [],
    ]);
  });

  test("no input means no input check", () => {
    expect(inputFactsRequest("prune", defaultConfig(commandSettings("prune").settings))).toStrictEqual(null);
  });
});
