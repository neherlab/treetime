# The input rows of the new-analysis page overflow on a narrow screen

At a viewport of 390 x 844 px (a phone in portrait), the rows of the input slots on the new-analysis page overlap and overflow the page. A browser check saw it on this layout and on the earlier one of the `rust` branch.

## Evidence

- Each slot row is a grid of three columns: a label of fixed width, the file names, and the actions (`grid-cols-[7.5rem_minmax(0,1fr)_auto]` in `function InputSlotRow()` of [packages/app-web/src/analysis/InputsSection.tsx](../../packages/app-web/src/analysis/InputsSection.tsx)). The label and the actions keep their width at every viewport, so only the file name column shrinks

> [!IMPORTANT]
> **Investigation required.** Confirm at 390 px which column overflows and whether the actions wrap, with a screenshot of the light and the dark theme.

## Fix direction

Stack the row below a breakpoint: the label and the actions on one line, the file names on the next, so that no column needs more than the width of the screen.

## Validation

- At 390 x 844 px and at 1440 px wide, each slot row stays inside the page, with no overlap and no horizontal scroll
