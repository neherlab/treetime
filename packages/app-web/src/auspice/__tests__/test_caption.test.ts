import { figureCaption } from "../caption";

describe("figure caption", () => {
  test("markup in a run title is written as text", () => {
    const [title, , , summary] = figureCaption({
      runs: [{ title: `<b>Flu</b> & "H3N2" 'all'`, command: "timetree" }],
      version: "1.0.0",
      updated: undefined,
      summary: "Showing <1 & 2>",
      mapAttribution: undefined,
      publications: [],
    });

    expect(title).toBe("&lt;b&gt;Flu&lt;/b&gt; &amp; &quot;H3N2&quot; &#39;all&#39;");
    expect(summary).toBe("Showing &lt;1 &amp; 2&gt;");
  });
});
