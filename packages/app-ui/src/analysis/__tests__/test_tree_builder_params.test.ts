import { offeredMethods, paramsProblems } from "../treeBuilderParams";

const OPTIONS = ["native-parsimony", "native-nj", "iqtree"].map((value) => ({ value, help: "" }));

describe("offered tree builders", () => {
  test.each([
    ["only the methods of the build", ["native-parsimony", "native-nj"], ["native-parsimony", "native-nj"]],
    ["every method before the build reports its methods", undefined, ["native-parsimony", "native-nj", "iqtree"]],
  ])("offers %s", (_, available, expected) => {
    const offered = offeredMethods(OPTIONS, available);

    expect(offered.map((option) => option.value)).toStrictEqual(expected);
  });
});

describe("tree-builder parameter problems", () => {
  test("name the field path of a value out of range", () => {
    const value = { iqtree: { model: { rates: { kind: "gamma", categories: 1 } } } };

    expect(paramsProblems("tree_builder_params", value)).toStrictEqual([
      { path: "tree_builder_params.iqtree.model.rates.categories", text: "Too small: expected number to be >=2" },
    ]);
  });

  test("accept parameters within range", () => {
    const value = { iqtree: { model: { rates: { kind: "gamma", categories: 2 } } } };

    expect(paramsProblems("tree_builder_params", value)).toStrictEqual([]);
  });
});
