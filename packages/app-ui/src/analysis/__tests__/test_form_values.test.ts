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

  test.each([["a list of lists", [["1-3"]], 'The settings form cannot hold the value [["1-3"]]']])(
    "rejects %s",
    (_, value, message) => {
      expect(() => toFormValue(value)).toThrow(new Error(message));
    },
  );

  test("rejects a single object", () => {
    expect(() => toFormValue({ name: "cp1" })).toThrow(
      new Error('The settings form cannot hold the value {"name":"cp1"}'),
    );
  });
});
