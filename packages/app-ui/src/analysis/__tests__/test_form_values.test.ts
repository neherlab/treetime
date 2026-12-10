import { fromFormConfig, toFormConfig, toFormValue } from "../formValues";

describe("form values", () => {
  test("keeps scalars, lists and lists of records with scalar and list fields", () => {
    const config = {
      max_iter: 2,
      relax: [1, 0],
      entries: [{ name: "cp1", sites: ["101-1600\\3"], weight: 2, on: true }, {}],
    };

    expect(fromFormConfig(toFormConfig(config))).toStrictEqual(config);
  });

  test("keeps the nested items of a list, with lists of lists and records inside records", () => {
    const config = {
      alignment: [
        "ha.fasta",
        {
          path: "aln.fasta",
          annotation: "annotation.gff3",
          partitions: [
            { name: "ORF1ab", cds: ["ORF1a", "ORF1b"], codon_positions: [[1, 2], [3]] },
            { cds: "each-rest" },
          ],
        },
      ],
    };

    expect(fromFormConfig(toFormConfig(config))).toStrictEqual(config);
  });

  test.each([
    ["an empty method entry", { tree_builder: "native-parsimony", tree_builder_params: { "native-parsimony": {} } }],
    [
      "maps inside maps",
      {
        tree_builder: "iqtree",
        tree_builder_params: {
          iqtree: {
            preset: "fast",
            polytomies: false,
            model: { substitution: "gtr", rates: { kind: "gamma", categories: 4 } },
          },
        },
      },
    ],
  ])("keeps the tree-builder parameters of a draft with %s", (_, config) => {
    expect(fromFormConfig(toFormConfig(config))).toStrictEqual(config);
  });

  test.each([
    ["a list of lists", [["1-3"]], 'The settings form cannot hold the value [["1-3"]]'],
    ["a map with a list of lists", { sites: [["1-3"]] }, 'The settings form cannot hold the value {"sites":[["1-3"]]}'],
  ])("rejects %s", (_, value, message) => {
    expect(() => toFormValue(value)).toThrow(new Error(message));
  });
});
