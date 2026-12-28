import { yearDateText } from "../format";

describe("format", () => {
  test("a date shows its calendar day, or its decimal year without one", () => {
    expect([
      yearDateText({ year: 2015.5, date: "2015-07-02" }),
      yearDateText({ year: -1909.59, date: "-01910-05-30" }),
      yearDateText({ year: -300_000.456 }),
    ]).toStrictEqual(["2015-07-02", "-01910-05-30", "-300000.46"]);
  });
});
