import { withField } from "../nestedValues";

describe("nested values", () => {
  test.each([
    ["sets a field", { preset: "fast" }, "polytomies", true, { preset: "fast", polytomies: true }],
    [
      "keeps the other fields when a field is unset",
      { preset: "fast", polytomies: true },
      "polytomies",
      undefined,
      { preset: "fast" },
    ],
    ["leaves no empty map when the last field is unset", { preset: "fast" }, "preset", undefined, undefined],
  ])("%s", (_, record, key, value, expected) => {
    expect(withField(record, key, value)).toStrictEqual(expected);
  });
});
