import type { UiDraft } from "@neherlab/app-contracts";

import { itemKeys, type ParkedCodings } from "../../settings/partitionModes";
import { filesForSetting, releasedUploads, storedSource, storedValue, storeInOrder } from "../fileSelection";

describe("files chosen for an input setting", () => {
  test("a list setting keeps every file and a single setting keeps the first", () => {
    expect([filesForSetting(["a", "b"], true), filesForSetting(["a", "b"], false)]).toStrictEqual([["a", "b"], ["a"]]);
  });

  test("files are stored one at a time in selection order", async () => {
    const events: string[] = [];

    const stored = await storeInOrder(
      ["ha", "na"],
      async (name) => {
        events.push(`start ${name}`);
        await Promise.resolve();
        events.push(`end ${name}`);

        return { name, path: `/inputs/${name}`, size: name.length };
      },
      () => {
        events.push("discard");
      },
    );

    expect([events, stored.map((file) => file.path)]).toStrictEqual([
      ["start ha", "end ha", "start na", "end na"],
      ["/inputs/ha", "/inputs/na"],
    ]);
  });

  test("the setting value and the source label follow the stored files", () => {
    const stored = [
      { name: "aligned.fasta", path: "/inputs/1/aligned.fasta", size: 8 },
      { name: "aligned.fasta", path: "/inputs/2/aligned.fasta", size: 6 },
    ];

    expect([
      storedValue(stored, true),
      storedValue(stored, false),
      storedValue([], true),
      storedSource(stored),
    ]).toStrictEqual([
      ["/inputs/1/aligned.fasta", "/inputs/2/aligned.fasta"],
      "/inputs/1/aligned.fasta",
      undefined,
      { label: "aligned.fasta, aligned.fasta", size: 14 },
    ]);
  });
});

describe("uploads released by a new draft", () => {
  const upload = { label: "a.gff3", origin: "upload", run_id: "r1" } as const;

  const previous: UiDraft = {
    command: "ancestral",
    config: {
      alignment: [{ path: "/up/aln.fasta", annotation: "/up/a.gff3", partitions: "cds" }],
      segment_alignments: [{ path: "/up/seg.fasta", annotation: "/up/s.gff3", partitions: "cds" }],
    },
    sources: {
      alignment: { ...upload, label: "aln.fasta" },
      segment_alignments: { ...upload, label: "seg.fasta" },
      annotation: upload,
    },
    upload_run_id: "r1",
    view: "main",
    search: "",
    changed_only: false,
    code_format: "yaml",
  };

  const segments = { segment_alignments: ["/up/seg.fasta"] };

  const kept = {
    [itemKeys("alignment", ["/up/aln.fasta"])[0] ?? ""]: { annotation: "/up/a.gff3" },
    [itemKeys("segment_alignments", segments.segment_alignments)[0] ?? ""]: { annotation: "/up/s.gff3" },
  };

  test.each<[string, UiDraft["config"], ParkedCodings, string[]]>([
    [
      "keeps the annotation of an item that still uses it",
      { alignment: [{ path: "/up/aln.fasta", annotation: "/up/a.gff3" }], ...segments },
      kept,
      [],
    ],
    [
      "keeps the annotations that the partition modes keep for the items of each setting",
      { alignment: ["/up/aln.fasta"], ...segments },
      kept,
      [],
    ],
    [
      "releases the annotation of an item that no longer uses it",
      { alignment: ["/up/aln.fasta"], ...segments },
      {},
      ["/up/a.gff3", "/up/s.gff3"],
    ],
    [
      "releases the files of a replaced item and the annotation kept for it",
      { alignment: ["/up/other.fasta"], ...segments },
      kept,
      ["/up/aln.fasta", "/up/a.gff3"],
    ],
  ])("%s", (_case, config, parked, released) => {
    expect(
      releasedUploads({ draft: previous, parked: {} }, { draft: { config, sources: previous.sources }, parked }),
    ).toStrictEqual(released);
  });
});
