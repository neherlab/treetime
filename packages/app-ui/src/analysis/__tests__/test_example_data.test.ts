import type { DataIndex, IndexedConfig, IndexedDataset, IndexedFile } from "@neherlab/app-contracts";

import { itemKeys } from "../../settings/partitionModes";
import {
  type AppConfig,
  appConfigs,
  configInputs,
  datasetDraft,
  exampleDataUrl,
  indexedDatasetInputs,
  localExampleIndex,
  localInputAssignment,
  matchingExampleFiles,
  uploadedConfigInputs,
  webExampleIndex,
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
  folder: "zika/20",
  content: "tree: tree.nwk\n",
  inputs: {
    metadata: [{ path: "zika/20/metadata.tsv", pointer: "/metadata" }],
    tree: [{ path: "zika/20/tree.nwk", pointer: "/tree" }],
  },
};

const MUGRATION: IndexedConfig = {
  path: "zika/20/mugration.yaml",
  command: "mugration",
  title: "Mugration of the zika dataset",
  folder: "zika/20",
  content: "tree: tree.nwk\n",
  inputs: {
    metadata: [{ path: "zika/20/metadata.tsv", pointer: "/metadata" }],
    tree: [{ path: "zika/20/tree.nwk", pointer: "/tree" }],
  },
};

const TIMETREE: AppConfig = {
  path: "flu/h3n2/20/timetree.yaml",
  command: "timetree",
  title: "Timetree of the flu dataset",
  folder: "flu/h3n2/20",
  content: "tree: tree.nwk\n",
  inputs: {
    alignment: [
      { path: "flu/h3n2/20/ha.fasta.xz", pointer: "/alignment/0" },
      { path: "flu/h3n2/20/aln.fasta.xz", pointer: "/alignment/1/path" },
      { path: "flu/h3n2/20/annotation.gff3", pointer: "/alignment/1/annotation" },
    ],
  },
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

  test.each([
    [
      "/home/user/.treetime/examples",
      [
        { key: "tree", value: "/home/user/.treetime/examples/zika/20/tree.nwk", label: "zika/20/tree.nwk" },
        { key: "metadata", value: "/home/user/.treetime/examples/zika/20/metadata.tsv", label: "zika/20/metadata.tsv" },
        {
          key: "alignment",
          value: ["/home/user/.treetime/examples/zika/20/aln.fasta.xz"],
          label: "zika/20/aln.fasta.xz",
        },
      ],
    ],
    [
      "C:\\TreeTime\\examples\\",
      [
        { key: "tree", value: "C:\\TreeTime\\examples\\zika\\20\\tree.nwk", label: "zika/20/tree.nwk" },
        { key: "metadata", value: "C:\\TreeTime\\examples\\zika\\20\\metadata.tsv", label: "zika/20/metadata.tsv" },
        { key: "alignment", value: ["C:\\TreeTime\\examples\\zika\\20\\aln.fasta.xz"], label: "zika/20/aln.fasta.xz" },
      ],
    ],
  ])("the desktop app fills a dataset from the examples folder %s", (folder, assignments) => {
    expect(indexedDatasetInputs(ZIKA_20, "timetree").map((input) => localInputAssignment(folder, input))).toStrictEqual(
      assignments,
    );
  });

  test("a config replaces each input it reads with the uploads, in the places of its items", () => {
    const uploaded = [...configInputs(CLOCK), ...configInputs(TIMETREE)].map((input) => ({
      input,
      stored: input.files.map(({ path }) => {
        const name = path.slice(path.lastIndexOf("/") + 1);

        return { name, path: `/up/${name}`, size: 7 };
      }),
    }));

    expect(uploadedConfigInputs(uploaded, "r1")).toStrictEqual({
      replace_inputs: {
        metadata: "/up/metadata.tsv",
        tree: "/up/tree.nwk",
        alignment: ["/up/ha.fasta.xz", { path: "/up/aln.fasta.xz", annotation: "/up/annotation.gff3" }],
      },
      sources: {
        metadata: { label: "metadata.tsv", size: 7, origin: "upload", run_id: "r1" },
        tree: { label: "tree.nwk", size: 7, origin: "upload", run_id: "r1" },
        alignment: {
          label: "ha.fasta.xz, aln.fasta.xz, annotation.gff3",
          size: 21,
          origin: "upload",
          run_id: "r1",
        },
      },
    });
  });

  test("a dataset keeps its annotation for the partition modes of its alignment", () => {
    const source = { label: "annotation.gff3", origin: "dataset" } as const;
    const alignment = { key: "alignment", value: ["/ex/aln.fasta.xz"], source: { ...source, label: "aln.fasta.xz" } };
    const annotation = { key: "annotation", value: ["/ex/annotation.gff3"], source };

    expect(datasetDraft([alignment, annotation])).toStrictEqual({
      assignments: [alignment],
      parked: { key: itemKeys("alignment", alignment.value)[0], coding: { annotation: "/ex/annotation.gff3" }, source },
    });
  });

  test("the example configs leave out the commands that only the command-line tool runs", () => {
    const index: DataIndex = {
      configs: [MUGRATION, CLOCK, TIMETREE],
      datasets: [ZIKA_20],
      files: FILES,
      pipelines: [],
    };

    expect([
      appConfigs(webExampleIndex(index)).map((config) => config.path),
      appConfigs(localExampleIndex({ folder: "/examples", index })).map((config) => config.path),
      appConfigs(localExampleIndex({ folder: "/examples" })),
    ]).toStrictEqual([[CLOCK.path, TIMETREE.path], [CLOCK.path, TIMETREE.path], []]);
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
