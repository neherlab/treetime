import type { JsonValue } from "@neherlab/app-contracts";

import { loadedSources } from "../../analysis/draftFiles";
import type { Draft } from "../../preferences/schema";
import { useDraftStore } from "../draft";
import { freshDraft, ownedDraft, restoredDraft } from "../draftSchema";
import { inputFile } from "../runs";

describe("draft inputs", () => {
  test("a second example config takes the data paths of its own files", () => {
    const first = { ...freshDraft("clock"), config: { tree: "tree.nwk" }, sources: { tree: example("dengue/100") } };

    const sources = loadedSources({
      command: "clock",
      config: { tree: "tree.nwk" },
      draft: first,
      files: { brought: true, inputs: [inputFile("tree.nwk", new Blob(["EBOLA"]))], data: DATA_EBOLA },
    });

    expect(sources["tree"]?.files).toStrictEqual([{ name: "tree.nwk", data: "ebola/362/tree.nwk" }]);
  });

  test("a pasted config keeps the sources of the inputs it leaves unchanged", () => {
    const draft = { ...freshDraft("clock"), config: { tree: "tree.nwk" }, sources: { tree: example("dengue/100") } };

    const sources = loadedSources({
      command: "clock",
      config: { tree: "tree.nwk", clock_filter: 2 },
      draft,
      files: { brought: false, inputs: [inputFile("tree.nwk", new Blob(["DENGUE"]))] },
    });

    expect(sources["tree"]).toBe(draft.sources.tree);
  });

  test("a late example fetch leaves a file attached after the reload", () => {
    const store = useDraftStore.getState();
    store.load({ ...freshDraft("clock"), config: { tree: "tree.nwk" }, sources: { tree: example("dengue/100") } }, []);
    const attached = inputFile("tree.nwk", new File(["OWN"], "tree.nwk"));
    store.setSource("tree", { label: "tree.nwk", files: [{ name: "tree.nwk" }] }, [attached]);

    store.restoreExampleFiles([
      { name: "tree.nwk", data: "dengue/100/tree.nwk", file: inputFile("tree.nwk", new Blob(["EXAMPLE"])) },
    ]);

    expect(useDraftStore.getState().files["tree.nwk"]).toBe(attached);
  });

  test("an example fetch fills the file that the restored draft names", () => {
    const store = useDraftStore.getState();
    store.load({ ...freshDraft("clock"), config: { tree: "tree.nwk" }, sources: { tree: example("dengue/100") } }, []);
    const fetched = inputFile("tree.nwk", new Blob(["EXAMPLE"]));

    store.restoreExampleFiles([{ name: "tree.nwk", data: "dengue/100/tree.nwk", file: fetched }]);

    expect(useDraftStore.getState().files["tree.nwk"]).toBe(fetched);
  });

  test("the draft keeps the annotation of each alignment item and drops a removed one", () => {
    const files = Object.fromEntries(
      ["a.fasta", "b.fasta", "a.gff3", "b.gff3"].map((name) => [name, inputFile(name, new Blob([name]))]),
    );

    const both = ownedDraft(withAlignment([item("a.fasta", "a.gff3"), item("b.fasta", "b.gff3")]), {}, files);
    const removed = ownedDraft(withAlignment([item("a.fasta", "a.gff3"), "b.fasta"]), {}, files);

    expect([Object.keys(both.files).toSorted(), Object.keys(removed.files).toSorted()]).toStrictEqual([
      ["a.fasta", "a.gff3", "b.fasta", "b.gff3"],
      ["a.fasta", "a.gff3", "b.fasta"],
    ]);
  });

  test("a restored draft drops attached files with the settings that name them and keeps example files", () => {
    const draft: Draft = {
      ...freshDraft("ancestral"),
      config: { alignment: [item("aln.fasta.xz", "own.gff3")], translations: "aa_{cds}.fasta" },
      sources: {
        alignment: { label: "aln.fasta.xz", files: [{ name: "aln.fasta.xz", data: "zika/20/aln.fasta.xz" }] },
        [ITEM_KEY]: { label: "own.gff3", files: [{ name: "own.gff3" }] },
        translations: { label: "aa_E.fasta", files: [{ name: "aa_E.fasta" }] },
      },
    };

    const restored = restoredDraft(draft);

    expect([restored.config, Object.keys(restored.sources), Object.values(restored.dropped).toSorted()]).toStrictEqual([
      { alignment: ["aln.fasta.xz"] },
      ["alignment"],
      ["aa_E.fasta", "own.gff3"],
    ]);
  });
});

const ITEM_KEY = "alignment\naln.fasta.xz\n1";

const DATA_EBOLA = new Map([["tree.nwk", "ebola/362/tree.nwk"]]);

function example(dataset: string) {
  return { label: "tree.nwk", files: [{ name: "tree.nwk", data: `${dataset}/tree.nwk` }] };
}

function item(path: string, annotation: string) {
  return { path, annotation, partitions: "cds" };
}

function withAlignment(alignment: JsonValue[]): Draft {
  return { ...freshDraft("timetree"), config: { alignment } };
}
