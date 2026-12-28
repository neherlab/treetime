import type { AlignmentItemMap } from "@neherlab/app-contracts";

import { codingItem, itemKeys, itemMode, modeItem, type PartitionMode, shownMode } from "../partitionModes";

const ANNOTATED = { path: "aln.fasta.xz", annotation: "annotation.gff3" };

describe("partition modes", () => {
  test.each<[string, AlignmentItemMap, PartitionMode]>([
    ["one partition per CDS", { ...ANNOTATED, partitions: "cds" }, "cds"],
    ["codon positions 1, 2, 3", { ...ANNOTATED, partitions: "codon-positions" }, "codon-positions"],
    [
      "SRD06 on a reading frame",
      { path: "aln.fasta.xz", reading_frame: 1, partitions: [{ codon_positions: [[1, 2], [3]] }] },
      "codon-12-3",
    ],
    [
      "each CDS split by position",
      { ...ANNOTATED, partitions: [{ cds: "each", codon_positions: "each" }] },
      "cds-codon",
    ],
    [
      "ORF1a and ORF1b split into 1+2 and 3, every other CDS alone",
      {
        ...ANNOTATED,
        partitions: [{ name: "ORF1ab", cds: ["ORF1a", "ORF1b"], codon_positions: [[1, 2], [3]] }, { cds: "each-rest" }],
      },
      "custom",
    ],
    ["no partitions", { path: "aln.fasta.xz" }, "whole"],
  ])("%s shows its mode", (_case, item, mode) => {
    expect(itemMode(item)).toBe(mode);
  });

  test.each<[PartitionMode, AlignmentItemMap]>([
    ["cds", { ...ANNOTATED, partitions: "cds" }],
    ["codon-positions", { ...ANNOTATED, partitions: "codon-positions" }],
    ["codon-12-3", { ...ANNOTATED, partitions: [{ codon_positions: [[1, 2], [3]] }] }],
    ["cds-codon", { ...ANNOTATED, partitions: [{ cds: "each", codon_positions: "each" }] }],
  ])("the mode %s writes its rules with the kept annotation", (mode, expected) => {
    const item = { path: "aln.fasta.xz" };

    expect(modeItem({ item, mode, kept: { annotation: "annotation.gff3" }, annotationRead: false })).toStrictEqual(
      expected,
    );
  });

  test.each<[string, boolean, AlignmentItemMap]>([
    ["drops the annotation that nothing reads", false, { path: "aln.fasta.xz", name: "sc2" }],
    ["keeps the annotation that translations read", true, { path: "aln.fasta.xz", name: "sc2", annotation: "a.gff3" }],
  ])("the whole file %s", (_case, annotationRead, expected) => {
    const item = { path: "aln.fasta.xz", name: "sc2", annotation: "a.gff3", partitions: "cds" as const };

    expect(modeItem({ item, mode: "whole", kept: {}, annotationRead })).toStrictEqual(expected);
  });

  test.each<[string, AlignmentItemMap, AlignmentItemMap]>([
    [
      "a preset as its rules",
      { ...ANNOTATED, partitions: "codon-positions" },
      { ...ANNOTATED, partitions: [{ codon_positions: "each" }] },
    ],
    [
      "the rules of a rule list unchanged",
      { ...ANNOTATED, partitions: [{ codon_positions: [[1, 2], [3]] }] },
      { ...ANNOTATED, partitions: [{ codon_positions: [[1, 2], [3]] }] },
    ],
    ["one rule per CDS for an annotated whole file", ANNOTATED, { ...ANNOTATED, partitions: [{ cds: "each" }] }],
  ])("custom opens %s", (_case, item, expected) => {
    expect(modeItem({ item, mode: "custom", kept: {}, annotationRead: false })).toStrictEqual(expected);
  });

  test("custom stays open on rules that equal a preset mode", () => {
    const item = { ...ANNOTATED, partitions: [{ codon_positions: [[1, 2], [3]] }] };

    expect([shownMode(item, true), shownMode(item, false)]).toStrictEqual(["custom", "codon-12-3"]);
  });

  test.each<[string, AlignmentItemMap, AlignmentItemMap]>([
    [
      "a reading frame keeps a codon mode",
      { ...ANNOTATED, partitions: "codon-positions" },
      { path: "aln.fasta.xz", reading_frame: 2, partitions: "codon-positions" },
    ],
    ["a reading frame ends a CDS mode", { ...ANNOTATED, partitions: "cds" }, { path: "aln.fasta.xz" }],
  ])("%s", (_case, item, expected) => {
    expect(codingItem(item, { reading_frame: 2 }, false)).toStrictEqual(expected);
  });

  test("items that read one file keep their own keys", () => {
    const keys = itemKeys("alignment", [
      { path: "aln.fasta", name: "first" },
      { path: "aln.fasta", name: "second" },
      "other.fasta",
    ]);

    expect(new Set(keys).size).toBe(3);
  });
});
