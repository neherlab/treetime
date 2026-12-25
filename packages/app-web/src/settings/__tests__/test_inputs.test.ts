import { commandSettings } from "@neherlab/app-ui/settings/catalog";
import { defaultConfig } from "@neherlab/app-ui/settings/config";
import { withSetting } from "@neherlab/app-ui/settings/json";

import { inputFactsRequest, pathList, runInputAssignments } from "../inputs";

describe("inputs", () => {
  test("the inputs of an earlier run become settings with their recorded paths", () => {
    const inputs = [
      { setting: "tree", pointer: "/tree", path: "/runs/a/inputs/tree.nwk", size: 1, sha256: "x" },
      { setting: "alignment", pointer: "/alignment/0", path: "/runs/a/inputs/one.fasta", size: 1, sha256: "y" },
      { setting: "alignment", pointer: "/alignment/1", path: "/runs/a/inputs/two.fasta", size: 1, sha256: "z" },
    ];

    expect(runInputAssignments("ancestral", inputs)).toStrictEqual([
      { key: "tree", value: "/runs/a/inputs/tree.nwk", label: "tree.nwk" },
      {
        key: "alignment",
        value: ["/runs/a/inputs/one.fasta", "/runs/a/inputs/two.fasta"],
        label: "one.fasta, two.fasta",
      },
    ]);
  });

  test("the input check sends the command and its configuration", () => {
    const config = withSetting(defaultConfig(commandSettings("clock").settings), "tree", "t.nwk");

    expect(inputFactsRequest("clock", config)).toStrictEqual({ command: "clock", config });
  });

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
