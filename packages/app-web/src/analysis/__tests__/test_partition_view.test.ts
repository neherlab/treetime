import { previewFresh, type PreviewRequest } from "../partitionView";

const CONFIG = { alignment: [{ path: "aln.fasta", annotation: "a.gff3", partitions: "cds" }] };

describe("partition preview", () => {
  test.each<[string, Partial<PreviewRequest>, boolean]>([
    ["the checked config is the current one", {}, true],
    ["the config changed since the request", { current: { alignment: ["aln.fasta"] } }, false],
    ["no check has answered", { checked: undefined }, false],
    ["the check answer is the previous one", { checkPending: true }, false],
    ["the input facts are the previous ones", { factsPending: true }, false],
  ])("shows as valid only when %s", (_case, change, fresh) => {
    const request = { checked: CONFIG, current: CONFIG, checkPending: false, factsPending: false, ...change };

    expect(previewFresh(request)).toBe(fresh);
  });
});
