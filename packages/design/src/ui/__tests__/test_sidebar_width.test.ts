import { assert, integer, property } from "fast-check";

import { sidebarWidthOrDefault, SIDEBAR_WIDTH_DEFAULT, SIDEBAR_WIDTH_MAX, SIDEBAR_WIDTH_MIN } from "../sidebar-width";

describe("stored sidebar width", () => {
  test("an unset width gives the default width", () => {
    expect(sidebarWidthOrDefault(undefined)).toBe(SIDEBAR_WIDTH_DEFAULT);
  });

  test("a stored width is restored", () => {
    expect(sidebarWidthOrDefault(420)).toBe(420);
  });

  test("a stored width outside the bounds is clamped", () => {
    expect(sidebarWidthOrDefault(9000)).toBe(SIDEBAR_WIDTH_MAX);
  });

  test("any stored width restores a width inside the bounds", () => {
    assert(
      property(integer({ min: 0, max: 4_294_967_295 }), (stored) => {
        const width = sidebarWidthOrDefault(stored);

        expect(width).toBeGreaterThanOrEqual(SIDEBAR_WIDTH_MIN);
        expect(width).toBeLessThanOrEqual(SIDEBAR_WIDTH_MAX);
      }),
    );
  });
});
