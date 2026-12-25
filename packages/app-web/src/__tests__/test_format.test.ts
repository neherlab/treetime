import { headlineText, yearDateText } from "../format";

describe("format", () => {
  test("the root date of the headline shows as its calendar month", () => {
    expect([
      headlineText({ root_date: { year: 2015.5, date: "2015-07-02" } }),
      headlineText({ root_date: { year: 2016, date: "2016-01-01" } }),
    ]).toStrictEqual(["Jul 2015", "Jan 2016"]);
  });

  test("a root date outside the four-digit years shows its calendar day or decimal year", () => {
    expect([
      headlineText({ root_date: { year: -1909.59, date: "-01910-05-30" } }),
      headlineText({ root_date: { year: 1e9 } }),
    ]).toStrictEqual(["-01910-05-30", "1000000000.00"]);
  });

  test("a date shows its calendar day, or its decimal year without one", () => {
    expect([
      yearDateText({ year: 2015.5, date: "2015-07-02" }),
      yearDateText({ year: -1909.59, date: "-01910-05-30" }),
      yearDateText({ year: -300_000.456 }),
    ]).toStrictEqual(["2015-07-02", "-01910-05-30", "-300000.46"]);
  });

  test("the headline shows the root date of a time tree before the rate", () => {
    expect(headlineText({ root_date: { year: 2013.9, date: "2013-11-24" }, clock_rate: 0.0008 })).toStrictEqual(
      "Nov 2013",
    );
  });

  test("the headline shows the clock rate of a clock run", () => {
    expect(headlineText({ clock_rate: 0.00081234, r_squared: 0.9 })).toStrictEqual("rate 8.12e-4");
  });

  test("the headline shows the recurrent substitutions of a homoplasy run", () => {
    expect([headlineText({ recurrent_substitutions: 42 }), headlineText({})]).toStrictEqual(["42 recurrent", ""]);
  });

  test("a non-finite headline value is shown as written", () => {
    expect(headlineText({ clock_rate: "nan" })).toStrictEqual("rate nan");
  });
});
