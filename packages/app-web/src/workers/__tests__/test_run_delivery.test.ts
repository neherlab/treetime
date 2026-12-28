import type { OutputFile } from "@neherlab/app-contracts";

import { deliveredOutputs } from "../run/delivery";
import type { DeliveredFile } from "../run/protocol";

describe("output delivery of a run", () => {
  test("a delivery short by one file is no success", () => {
    const delivery = deliveredOutputs([TREE, AUSPICE], [file(TREE)]);

    expect("problem" in delivery).toBe(true);
  });

  test("a file sent twice in place of another is no success", () => {
    const delivery = deliveredOutputs([TREE, AUSPICE], [file(TREE), file(TREE)]);

    expect("problem" in delivery).toBe(true);
  });

  test("a complete delivery publishes each named file with its own contents", () => {
    const tree = file(TREE);
    const auspice = file(AUSPICE);

    const delivery = deliveredOutputs([TREE, AUSPICE], [auspice, tree]);

    expect(delivery).toStrictEqual({
      outputs: [
        { ...TREE, blob: tree.blob },
        { ...AUSPICE, blob: auspice.blob },
      ],
    });
  });
});

const TREE: OutputFile = { path: "timetree.nwk", kind: "nwk", description: "Time tree" };

const AUSPICE: OutputFile = { path: "auspice.json", kind: "auspice", description: "Auspice" };

function file({ path }: OutputFile): DeliveredFile {
  return { path, blob: new Blob([path]) };
}
