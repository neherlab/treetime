import type { DataIndex, IndexedConfig, IndexedDataset, IndexedFile } from "@neherlab/app-contracts";

import type { DraftSource } from "../../preferences/schema";
import { itemKeys } from "../../settings/partitionModes";
import {
  type AppConfig,
  appConfigs,
  datasetDraft,
  exampleDataUrl,
  indexedDatasetInputs,
  matchingExampleFiles,
} from "../exampleData";

const ZIKA_20: IndexedDataset = {
  name: "zika/20",
  inputs: [
    { kind: "tree", path: "zika/20/tree.nwk" },
    { kind: "alignment", path: "zika/20/aln.fasta.xz" },
    { kind: "metadata", path: "zika/20/metadata.tsv" },
  ],
};

const CLOCK: AppConfig = {
  path: "zika/20/clock.yaml",
  command: "clock",
  title: "Clock of the zika dataset",
  content: "tree: tree.nwk\n",
  files: [],
};

const MUGRATION: IndexedConfig = {
  path: "zika/20/mugration.yaml",
  command: "mugration",
  title: "Mugration of the zika dataset",
  content: "tree: tree.nwk\n",
  files: [],
};

const TIMETREE: AppConfig = {
  path: "flu/h3n2/20/timetree.yaml",
  command: "timetree",
  title: "Timetree of the flu dataset",
  content: "tree: tree.nwk\n",
  files: [],
};

const FILES: IndexedFile[] = [
  { path: "ebola/20/tree.nwk", size: 1 },
  { path: "zika/20/aln.fasta.xz", size: 2 },
  { path: "zika/20/metadata.tsv", size: 3 },
  { path: "zika/20/tree.nwk", size: 4 },
  { path: "zika/country_weights.csv", size: 5 },
];

describe("example data", () => {
  test.each([
    ["/", "index.json", "/data/index.json"],
    ["/treetime/", "index.json", "/treetime/data/index.json"],
    ["/treetime", "zika/20/tree.nwk", "/treetime/data/zika/20/tree.nwk"],
    ["./", "lassa/L/my tree#1.nwk", "./data/lassa/L/my%20tree%231.nwk"],
  ])("the base path %s puts %s at %s", (base, path, url) => {
    expect(exampleDataUrl(base, path)).toBe(url);
  });

  test("a dataset uploads the input files of the command, alignments as lists", () => {
    expect(indexedDatasetInputs(ZIKA_20, "timetree")).toStrictEqual([
      { key: "tree", list: false, path: "zika/20/tree.nwk" },
      { key: "metadata", list: false, path: "zika/20/metadata.tsv" },
      { key: "alignment", list: true, path: "zika/20/aln.fasta.xz" },
    ]);
  });

  test("a dataset uploads only the files of inputs the command has", () => {
    expect(indexedDatasetInputs(ZIKA_20, "clock").map((input) => input.path)).toStrictEqual([
      "zika/20/tree.nwk",
      "zika/20/metadata.tsv",
    ]);
  });

  test("a dataset keeps its annotation for the partition modes of its alignment", () => {
    const source: DraftSource = { label: "annotation.gff3", origin: "dataset", files: [] };

    const alignment = {
      key: "alignment",
      value: ["/ex/aln.fasta.xz"],
      source: { ...source, label: "aln.fasta.xz" },
      files: [],
    };

    const annotation = { key: "annotation", value: ["/ex/annotation.gff3"], source, files: [] };

    expect(datasetDraft([alignment, annotation])).toStrictEqual({
      assignments: [alignment],
      parked: {
        key: itemKeys("alignment", alignment.value)[0],
        coding: { annotation: "/ex/annotation.gff3" },
        source,
        files: [],
      },
    });
  });

  test("the example configs leave out the commands that only the command-line tool runs", () => {
    const index: DataIndex = {
      configs: [MUGRATION, CLOCK, TIMETREE],
      datasets: [ZIKA_20],
      files: FILES,
      pipelines: [],
    };

    expect([appConfigs(index).map((config) => config.path), appConfigs(undefined)]).toStrictEqual([
      [CLOCK.path, TIMETREE.path],
      [],
    ]);
  });

  test.each([
    ["", FILES.map((file) => file.path)],
    ["zika tree", ["zika/20/tree.nwk"]],
    ["weights", ["zika/country_weights.csv"]],
    ["nwk", ["ebola/20/tree.nwk", "zika/20/tree.nwk"]],
    ["sars", []],
  ])("the example files matching %j are %j", (query, paths) => {
    expect(matchingExampleFiles(FILES, query).map((file) => file.path)).toStrictEqual(paths);
  });
});
