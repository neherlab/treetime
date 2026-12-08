import type { JsonValue } from "@neherlab/app-contracts";

import { DEFAULT_SHARING, EVERY_PARTITION, GIVEN_GROUPS, OTHER_VALUE, sharingMode } from "../shareGroups";

const NONE = [{ value: "none", help: "No share group: every partition fits its own model." }];

describe("share group modes", () => {
  test.each<[string, JsonValue | undefined, string]>([
    ["an unset setting", undefined, DEFAULT_SHARING],
    ["an empty list", [], DEFAULT_SHARING],
    ["the value that stands alone", ["none"], "none"],
    ["a list of groups", [{ partitions: ["a", "b"], params: ["frequencies"] }], GIVEN_GROUPS],
    ["the parameters that every partition shares", ["exchange-rates, frequencies"], EVERY_PARTITION],
    ["a parameter list beside a group", ["exchange-rates", { params: ["frequencies"] }], OTHER_VALUE],
  ])("%s shows the mode of its value", (_case, value, expected) => {
    expect(sharingMode(value, NONE)).toBe(expected);
  });
});
