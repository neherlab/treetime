import type { PartitionRule } from "@neherlab/app-contracts";

import {
  type AxisState,
  type AxisValue,
  axisState,
  axisValue,
  cdsGroups,
  codonState,
  type RuleKind,
  ruleKind,
  withCodonPositions,
  withGroupToggled,
  withKind,
  withLabelSelection,
  withLabelText,
} from "../partitionRules";

describe("partition rules", () => {
  test.each<[string, PartitionRule, RuleKind]>([
    ["CDS group", { name: "ORF1ab", cds: ["ORF1a", "ORF1b"], codon_positions: [[1, 2], [3]] }, "coding"],
    ["peptides of one CDS", { cds: ["YP_009724389.1"], peptides: "each" }, "coding"],
    ["codon positions only", { codon_positions: [[1, 2], [3]] }, "coding"],
    ["non-coding sites with JC69", { noncoding: true, model: "jc69" }, "noncoding"],
    ["site ranges", { sites: ["1-300", "301-900\\3"] }, "sites"],
    ["no selecting key", { name: "rest" }, "fallback"],
  ])("a rule of %s has its kind", (_case, rule, kind) => {
    expect(ruleKind(rule)).toBe(kind);
  });

  test.each<[string, AxisValue<string>, AxisState<string>]>([
    ["each-rest", "each-rest", { choice: "each-rest", selected: [], blocks: [] }],
    [
      "a list of CDSs",
      ["OPG161", "OPG164"],
      { choice: "together", selected: ["OPG161", "OPG164"], blocks: [["OPG161", "OPG164"]] },
    ],
    ["a list of single blocks", [["S"], ["N"]], { choice: "apart", selected: ["S", "N"], blocks: [["S"], ["N"]] }],
  ])("the picker shows %s and writes it back", (_case, value, state) => {
    expect([axisState(value), axisValue(state.choice, state.selected)]).toStrictEqual([state, value]);
  });

  test("the picker keeps the blocks of uneven blocks for display", () => {
    expect(axisState<string>([["A", "B"], ["C"]])).toStrictEqual({
      choice: "apart",
      selected: ["A", "B", "C"],
      blocks: [["A", "B"], ["C"]],
    });
  });

  test.each<[string, AxisValue<string>, string, AxisValue<string>]>([
    ["a changed label keeps the other blocks", [["p1", "p2"], ["p3"]], "p1\np2\n\np4", [["p1", "p2"], ["p4"]]],
    ["a whitespace-only edit keeps the blocks", [["p1", "p2"], ["p3"]], "p1\np2\n\np3\n \n", [["p1", "p2"], ["p3"]]],
    [
      "a label with spaces stays one label",
      ["ORF1a"],
      "ORF1a\nRNA-dependent RNA polymerase",
      ["ORF1a", "RNA-dependent RNA polymerase"],
    ],
  ])("a label text edit: %s", (_case, value, text, expected) => {
    expect(withLabelText(value, text)).toStrictEqual(expected);
  });

  test.each<[string, AxisValue<string>, string[], AxisValue<string>]>([
    ["a selected label joins as its own block", [["A", "B"], ["C"]], ["A", "B", "C", "D"], [["A", "B"], ["C"], ["D"]]],
    ["a deselected label leaves its block", [["A", "B"], ["C"]], ["A", "C"], [["A"], ["C"]]],
    ["a selected label joins a flat list", ["A", "B"], ["A", "B", "C"], ["A", "B", "C"]],
  ])("a label selection: %s", (_case, value, labels, expected) => {
    expect(withLabelSelection(value, labels)).toStrictEqual(expected);
  });

  test.each<[string, PartitionRule, number[], number[][]]>([
    ["left out", { cds: "each" }, [1, 2, 3], [[1, 2, 3]]],
    ["1+2 and 3", { codon_positions: [[1, 2], [3]] }, [1, 2, 3], [[1, 2], [3]]],
    ["a list", { codon_positions: [3, 1] }, [1, 3], [[1, 3]]],
  ])("codon positions %s show their toggles and blocks", (_case, rule, positions, blocks) => {
    expect(codonState(rule)).toStrictEqual({ positions, blocks, rest: false });
  });

  test.each<[string, PartitionRule, number[], PartitionRule]>([
    [
      "all positions of a CDS rule leave the key out",
      { cds: "each", codon_positions: [3] },
      [1, 2, 3],
      { cds: "each" },
    ],
    [
      "all positions of a codon-only rule stay explicit",
      { codon_positions: [3] },
      [3, 1, 2],
      { codon_positions: "all" },
    ],
    ["some positions form one block", { cds: "each" }, [3, 1], { cds: "each", codon_positions: [1, 3] }],
  ])("%s", (_case, rule, positions, expected) => {
    expect(withCodonPositions(rule, positions)).toStrictEqual(expected);
  });

  test.each<[RuleKind, PartitionRule]>([
    ["coding", { name: "x", model: "jc69", cds: "all", sites: ["1-9"] }],
    ["noncoding", { name: "x", model: "jc69", noncoding: true, sites: ["1-9"] }],
    ["sites", { name: "x", model: "jc69", sites: ["1-9"] }],
    ["fallback", { name: "x", model: "jc69" }],
  ])("a site rule switched to %s keeps its name, model and sites", (kind, expected) => {
    expect(withKind({ name: "x", model: "jc69", sites: ["1-9"] }, kind)).toStrictEqual(expected);
  });

  test("a coding rule switched to non-coding drops its axes", () => {
    const rule: PartitionRule = { name: "x", peptides: "each", codon_positions: [3] };

    expect(withKind(rule, "noncoding")).toStrictEqual({ name: "x", noncoding: true });
  });

  test("the CDSs of a gene group by the gene and toggle as one block", () => {
    const orf1a = { label: "ORF1a", gene: "ORF1ab", coding_length: 13_203, owned_sites: 13_200, peptides: [] };
    const orf1b = { label: "ORF1b", gene: "ORF1ab", coding_length: 8088, owned_sites: 8085, peptides: [] };
    const s = { label: "S", gene: "S", coding_length: 3822, owned_sites: 3822, peptides: [] };
    const orf1ab = { gene: "ORF1ab", cds: [orf1a, orf1b] };

    expect([
      cdsGroups([orf1a, orf1b, s]),
      withGroupToggled(["S"], orf1ab),
      withGroupToggled(["ORF1a", "ORF1b", "S"], orf1ab),
    ]).toStrictEqual([[orf1ab, { gene: "S", cds: [s] }], ["S", "ORF1a", "ORF1b"], ["S"]]);
  });
});
