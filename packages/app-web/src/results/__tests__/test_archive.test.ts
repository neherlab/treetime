import { type ObjectUrls, prepareArchive, zipOutputs } from "../archive";

describe("output archive", () => {
  test("a ZIP whose entry cannot be read is never offered as a download", async () => {
    const urls = new RecordedUrls();

    const entries = [
      { name: "tree.nwk", blob: new Blob(["(a,b);"]) },
      { name: "auspice.json", blob: new UnreadableBlob(["{}"]) },
    ];

    const archive = await prepareArchive(async () => zipOutputs(entries), urls, new AbortController().signal);

    expect([archive.status, urls.created]).toStrictEqual(["failed", 0]);
  });

  test("a ZIP of readable entries is offered once it is complete", async () => {
    const urls = new RecordedUrls();

    const entries = [
      { name: "tree.nwk", blob: new Blob(["(a,b);"]) },
      { name: "auspice.json", blob: new Blob(["{}"]) },
    ];

    const archive = await prepareArchive(async () => zipOutputs(entries), urls, new AbortController().signal);

    expect([archive.status, urls.created]).toStrictEqual(["ready", 1]);
  });

  test("a ZIP that completes after its build was cancelled is never offered", async () => {
    const urls = new RecordedUrls();
    const build = new AbortController();

    const archive = await prepareArchive(
      async () => {
        build.abort();

        return zipOutputs([{ name: "tree.nwk", blob: new Blob(["(a,b);"]) }]);
      },
      urls,
      build.signal,
    );

    expect([archive.status, urls.created]).toStrictEqual(["failed", 0]);
  });
});

class UnreadableBlob extends Blob {
  override stream(): ReadableStream<Uint8Array<ArrayBuffer>> {
    return new ReadableStream({
      pull: (controller) => {
        controller.error(new Error("the file is no longer readable"));
      },
    });
  }
}

class RecordedUrls implements ObjectUrls {
  created = 0;
  revoked = 0;

  createObjectURL(): string {
    this.created += 1;

    return `blob:${String(this.created)}`;
  }

  revokeObjectURL(): void {
    this.revoked += 1;
  }
}
