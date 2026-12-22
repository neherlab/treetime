# Auspice defects and missing hooks are fixed only in the local patch

## Problem

The TreeTime apps embed the source modules of Auspice 3.2.0 and change them through the Bun patch `patches/auspice@3.2.0.patch`, registered in `patchedDependencies` of the root `package.json`. Each change below fixes a defect of Auspice, or adds a hook that an embedding app needs. Each upgrade must check which changes the new release still needs.

The patch targets Auspice 3.2.0 (`db211cc6`). It also applied without conflicts to `master` at `a598dbd9`. A clean application does not rule out a different upstream fix for the same problem.

| Area                     | Changes                                                                                                                                                                                                   |
| ------------------------ | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Embedding                | [Hooks for embedding apps](#hooks-for-embedding-apps)                                                                                                                                                     |
| Branch lengths and dates | [Branch length that the trees lack](#branch-length-that-the-trees-lack), [Partial dates](#partial-dates), [Empty mutation counts](#empty-mutation-counts), [Single branch length](#single-branch-length)  |
| Second tree              | [Genome map of a second tree](#genome-map-of-a-second-tree), [Removal of a second tree](#removal-of-a-second-tree), [Tangle timer](#tangle-timer)                                                         |
| Tree drawing             | [Drawing after unmount](#drawing-after-unmount), [Clip area IDs](#clip-area-ids), [Tree labels](#tree-labels), [Scatterplot axis titles](#scatterplot-axis-titles), [Resize animation](#resize-animation) |
| Sidebar                  | [Date range slider under React 19](#date-range-slider-under-react-19), [Keyboard, names, and toggle height](#keyboard-names-and-toggle-height)                                                            |
| Map                      | [Map mounted again](#map-mounted-again), [Basemap of an http page](#basemap-of-an-http-page), [Coordinates of dropped metadata](#coordinates-of-dropped-metadata)                                         |
| Entropy chart            | [Entropy chart under StrictMode](#entropy-chart-under-strictmode), [Entropy axis ticks](#entropy-axis-ticks)                                                                                              |
| Download                 | [SVG download](#svg-download)                                                                                                                                                                             |

## Fix

For each change:

1. Check in the current `master` of [nextstrain/auspice](https://github.com/nextstrain/auspice) that the defect still exists
2. Reproduce the problem on the unpatched release. Include a failing Jest test or the reproduction in the upstream pull request. For an embedding hook, show the behavior in an embedding app
3. After an Auspice release contains the change, set the new version of `auspice` in `packages/app-ui/package.json` and in the `patchedDependencies` key of the root `package.json`, write the patch again without these hunks (see [Editing the patch](#editing-the-patch)), and delete the section from this file
4. Validate with `just typecheck`, `just test-ts`, and the same case in the patched viewer. Use the steps below where given

Bun refuses to install when the patch no longer applies to a new Auspice version, so an upgrade without step 3 fails visibly. When the patch has no changes left, delete the patch file, its `patchedDependencies` entry, and this file.

Keep each fix of an Auspice defect free of TreeTime specifics, so that an upstream contribution can take its code unchanged.

## Editing the patch

The patch is a Git diff against the published Auspice package. Never write it with `bun patch --commit`, because Bun adds its `.bun-tag-*` marker files to the patch. Edit it against a copy of the published package instead:

1. Run `npm pack auspice@<version>` in a scratch directory, and extract the archive twice: once as the base, once for editing
2. In the copy for editing, apply the current patch with `patch -p1 < <treetime>/patches/auspice@<version>.patch`, and edit the files
3. Run `git init`, `git add -A` and `git commit` in the base copy, copy the edited `src/` over it, and write the patch with `git diff --full-index > auspice@<version>.patch`
4. Replace the patch file, delete `node_modules/auspice`, `node_modules/.bun/auspice@*` and the patched copies of Auspice in the Bun install cache (`auspice@<version>@@@1_patch_hash=*` in the Bun folder that `./dev/cache-env --side container --get BUN_INSTALL_CACHE_DIR` prints), and run `./dev/docker/run bun install`. Bun can otherwise install a patched copy from an earlier version of the patch file. Check that the files in `packages/app-ui/node_modules/auspice` contain the change
5. Delete Vite's dependency cache (`node_modules/.vite` of the app packages) and restart the dev server, because Vite bundles Auspice again only when `bun.lock` or the file list of `patches/` changes, and an edit inside the patch file changes neither

[N-app-ui-auspice-module-contract-maintained-by-hand.md](N-app-ui-auspice-module-contract-maintained-by-hand.md) describes the check of the module declarations at an upgrade.

## Embedding

### Hooks for embedding apps

The TreeTime apps render Auspice components inside their own pages and build the Auspice sources with their own Vite configuration (`function auspice()` in `packages/app-ui/build/auspice-vite.ts`). Auspice assumes its own app and build in several places:

- **Extensions registry** ([util/extensions.ts#L7-L38](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/util/extensions.ts#L7-L38)): Auspice reads its extensions from a build-time `EXTENSION_DATA` variable and loads them through webpack's `require.context("@extensions")`, which Vite does not provide. The patch imports the registry from the `@extensions` module, which `function auspice()` aliases to `packages/app-ui/src/auspice/extensions.ts`. `getExtension()` also returns registered values that are falsy, such as `false`. The registry holds plain data only, because Vite's dependency optimizer bundles the alias target into the pre-bundled Auspice modules, so a component or a React context in it would exist twice in the dev server
- **Figure caption** ([download/helperFunctions.js#L791](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/download/helperFunctions.js#L791)): the SVG download writes the text lines of a Nextstrain dataset below the figure: the page address, the data use terms and the CC-BY license. The patch adds a `caption` parameter to the asynchronous `SVG()`, after `temporalTree`, that replaces these lines, which TreeTime uses to name the run, the command and the TreeTime version
- **Download modal** ([modal/Modal.jsx#L29](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/modal/Modal.jsx#L29)): the "d" key opens Auspice's download modal when it is rendered. The patch skips the key when the `downloadModal` extension is `false`. TreeTime renders no download modal
- **Kept view** ([tree/phyloTree/phyloTree.ts#L39](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/tree/phyloTree/phyloTree.ts#L39)): once the tree is drawn, Auspice keeps the zoom on the drawn nodes only. The patch lets a new drawing of the same nodes take the zoom from the previous drawing

## Branch lengths and dates

`packages/app-ui/src/auspice/__tests__/test_branch_lengths.test.tsx` covers the four changes of this group in TreeTime.

### Branch length that the trees lack

Auspice computes the branch lengths that the trees offer (`availableDistanceMeasures`, [actions/recomputeReduxState.js#L482-L490](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/actions/recomputeReduxState.js#L482-L490)), but keeps the selected branch length (`distanceMeasure`, by default the time) when the trees do not offer it:

- Each load of a tree without dates starts with the time, and only the final error check switches it to the first branch length the tree has, with the console error "Requested distance measure 'num_date' is not valid"
- A second tree without dates, opened next to a tree in the time view, gets no positions: its nodes have no value for the selected branch length, and the Branch Length select shows no selection. The compare page of TreeTime shows two runs this way

**Patch**: `modifyControlsStateViaTree()` switches to the first branch length the trees offer when they do not offer the selected one, and `createTreeTooState()` ([actions/recomputeReduxState.js#L1158](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/actions/recomputeReduxState.js#L1158)) computes the branch lengths of the main tree again, because the second tree can change the selection.

### Partial dates

Auspice offers the time branch length, the clock layout and the date controls when the root node of the tree has a date (`num_date`, [util/computeDistanceMetric.ts#L101-L108](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/util/computeDistanceMetric.ts#L101-L108)). In a tree where some nodes have no date, Auspice offers the time view and leaves these nodes out of the drawing, because their positions on the time axis are not numbers. Augur trees and trees of other tools can have such nodes, and the compare page draws a second tree that may lack dates where the first has them.

**Patch**: `findAvailableDistanceMeasures()` offers `num_date` only when every node of the tree has a date. Auspice offers the branch lengths that both trees have when a second tree is shown, so a second tree with undated nodes also removes the time view. Trees with undated nodes are shown by divergence or mutation counts, with no time branch length, clock layout or date controls.

**Upstream test**: a tree whose root and some tips have `num_date` and one tip lacks it yields no `num_date` among the available measures, and a fully dated tree still yields it. Oracle: the time axis needs a numeric date for every drawn node.

**Manual check**: a tree with an undated tip opens by divergence and offers no time controls.

### Empty mutation counts

Auspice offers a mutation-count branch length for the nucleotide sequence and for each CDS of the genome map (`meta.genome_annotations`), whether or not the tree has mutations in it ([util/computeDistanceMetric.ts#L110-L118](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/util/computeDistanceMetric.ts#L110-L118)). A count without any mutation on the tree places every node at zero, so the tree collapses into a vertical line. TreeTime writes a CDS into the genome map for every annotated CDS of a run with amino-acid translation, also when its sequence does not change on the tree. A second tree with the genome map of the main tree but without mutations in some of its CDSs has the same problem.

**Patch**: `findAvailableDistanceMeasures()` offers a mutation count only for the nucleotide sequence or a CDS with at least one valid mutation (by Auspice's `validMutation()`) on the tree.

### Single branch length

Auspice shows the Branch Length select of the sidebar for every tree in the rectangular, radial and unrooted layouts ([controls/choose-metric.tsx#L64-L66](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/controls/choose-metric.tsx#L64-L66)). A tree with one branch length, for example a TreeTime run without dates and without sequences, gets a select whose only option is "divergence". Auspice 3.1.0 hid the control unless the tree had both divergence and dates.

**Patch**: `ChooseMetric` renders nothing when the trees offer fewer than two branch lengths.

## Second tree

### Genome map of a second tree

When a second tree is shown, Auspice computes the genotypes of the second tree only when both trees have the same genome map (`metadata.identicalGenomeMapAcrossBothTrees`). `instantiateSecondTree()` calls `updateMetadataStateViaSecondTree()` with a copy of the metadata (`{...metadata}`) and discards the copy ([actions/recomputeReduxState.js#L1173](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/actions/recomputeReduxState.js#L1173)), so the flag is never set, and a coloring by genotype leaves the second tree in the color of missing values (`#ADB1B3`) even when the genome maps are identical. On the compare page, the two runs usually share the genome annotation, because they read the same alignment.

**Patch**: `instantiateSecondTree()` keeps the copy that the comparison marks and returns it as the metadata. The test "a second tree with the same genome map is colored by genotype" in `packages/app-ui/src/auspice/__tests__/test_store.test.ts` covers it in TreeTime.

### Removal of a second tree

Auspice offers the branch lengths that both trees have while a second tree is shown. When the user removes the second tree ([controls/choose-second-tree.js#L63](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/controls/choose-second-tree.js#L63)), the reducer of `REMOVE_TREE_TOO` ([reducers/controls.ts#L509](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/reducers/controls.ts#L509)) keeps that list, so the main tree offers no time view or mutation count that only the second tree lacked, until the page loads again. The defect does not show in TreeTime, which builds a new store for each pair of runs and never removes a second tree. The patch shares this fix with other apps that embed Auspice.

**Patch**: the thunk `removeSecondTree()` dispatches `REMOVE_TREE_TOO` with the branch lengths of the main tree, the reducer takes them, and the second-tree select dispatches the thunk.

### Tangle timer

When two trees are drawn side by side, as on the compare page, Auspice draws lines between the tips of the same name (the tanglegram). After a resize, `componentDidUpdate()` of the tangle component removes the lines and starts a timer that draws them again after 1 s ([tree/tangle/index.js#L72-L81](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/tree/tangle/index.js#L72-L81)). The timer is never reset after it fires, so at the next resize the component clears the fired timer instead of removing the old lines, and the old lines stay for 1 s at their old positions. The timer is also never cleared on unmount, so a redraw that is still pending when the user leaves the page draws into an SVG that is no longer in the document.

**Patch**: the timer callback sets `this.timeout = false` before `drawLines()`, and a new `componentWillUnmount()` clears a pending timer.

**Upstream test**: mount `Tangle` with fake timers, change `width` twice with the timer run out between the changes, and assert that the second change removes the `.tangleLine` elements; unmount with a pending timer and assert that `drawLines` does not run. Oracle: the lines are removed at a resize and drawn again after it ends.

**Manual check**: resize the compare page with two trees. The old lines disappear at once at every resize, and no console error appears after leaving the page during a redraw.

## Tree drawing

### Drawing after unmount

The [changes in `phyloTree.ts`](../../patches/auspice@3.2.0.patch#L1351-L1381) initialize the disposal flag, attach `dispose()` and restore the zoom on remount. The [embedding hooks](#hooks-for-embedding-apps) also use that zoom state.

The tree component removes its drawing when it unmounts ([tree/tree.tsx#L81-L86](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/tree/tree.tsx#L81-L86)), but the tree objects keep their pending drawing steps: staged transitions of an update, and the timers that draw tip labels. When a result view closes during an update (for example, the user opens another run right after a change of the coloring), these steps run against a drawing that is no longer in the document.

**Patch**: `componentWillUnmount()` calls a new `PhyloTree.prototype.dispose` on each tree object before the drawing is removed. It sets `disposed` and clears the drawing, and the later stages of a staged transition and the tip label timers do nothing on a disposed tree.

**Upstream test**: with fake timers, start an update of a `PhyloTree` that stages transitions and tip label timers, call `dispose()`, run all timers, and assert that no element is added to or changed in the SVG. Oracle: a disposed tree must not draw.

**Manual check**: change the coloring of a large tree and open another run at once. The console shows no error from the closed view.

### Clip area IDs

Every tree object creates a `<clipPath>` with the fixed ID `treeClip` ([tree/phyloTree/renderers.ts#L524](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/tree/phyloTree/renderers.ts#L524)), and all branch, tip, label and grid groups clip to `url(#treeClip)` ([tree/phyloTree/renderers.ts#L224](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/tree/phyloTree/renderers.ts#L224), [tree/phyloTree/labels.js#L138](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/tree/phyloTree/labels.js#L138), [tree/phyloTree/grid.js#L37-L40](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/tree/phyloTree/grid.js#L37-L40)). Element IDs are unique per document, and the browser resolves a duplicated ID to the first element. The compare page draws the trees of two runs side by side, so both trees would clip to the clip area of the tree drawn first. The SVG download would also write both clip areas under one ID.

The legend has the same problem: every legend clips its first column to the clip area `legendFirstColumnClip` ([legend/legend.tsx#L220](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/legend/legend.tsx#L220), [legend/legend.tsx#L234](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/legend/legend.tsx#L234)). The tree and the map each show a legend, so the second legend would clip to the area of the first.

**Patch**: the clip ID of a tree comes from its tree ID (`treeClip-LEFT`, `treeClip-RIGHT`) in the groups `tips`, `branchTee`, `branchStem`, `regression`, `branchLabels`, `majorGrid` and `minorGrid`, and each legend instance gets its own clip ID from an instance counter.

**Upstream test**: render two `PhyloTree` objects with the IDs `LEFT` and `RIGHT` into one document, and assert that the document holds two `<clipPath>` elements with distinct IDs and that the groups of each tree reference the clip path of their own tree. Oracle: the SVG rule that an element ID is unique in a document.

**Manual check**: on the compare page with two runs, each tree clips to its own area, and the downloaded SVG holds unique clip IDs.

### Tree labels

Auspice cuts or misplaces several labels of the tree drawing:

- **Branch labels near the root**: in the rectangular, clock and scatter layouts, each branch label ends 5 px before its node on the root side ([tree/phyloTree/labels.js#L149-L151](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/tree/phyloTree/labels.js#L149-L151)). The margin on that side is 5 px, and 40 px in the clock and scatter layouts ([tree/phyloTree/layouts.ts#L362](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/tree/phyloTree/layouts.ts#L362)), so the label of a branch that starts near the root, such as the first clade after the root, is wider than the space before its node and its beginning is cut off. How much is cut off depends on the tree width. The clip area ([tree/phyloTree/renderers.ts#L516-L517](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/tree/phyloTree/renderers.ts#L516-L517)) also cuts labels in the margin
- **Tip label margin** ([tree/phyloTree/layouts.ts#L642-L666](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/tree/phyloTree/layouts.ts#L642-L666)): the margin on the tip side is estimated from the number of characters of the labels, so it is too narrow for labels with wide letters (such as "W") and too wide for narrow ones. It is reserved only while fewer than 75 tips are in view, although labels are drawn while fewer than 75 visible tips are in view: in a zoomed clade where filters hide most tips (such as a tip focused from a root-to-tip plot), the labels of the visible tips get no margin and are cut at the edge
- **Grid and axis labels**: x-axis labels are centered on their grid line, so the labels of grid lines near the left or right edge of the SVG are cut off ([tree/phyloTree/grid.js#L388](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/tree/phyloTree/grid.js#L388)). Labels of grid lines at the top or bottom edge are cut. The baseline of the x-axis title sits 1 px above the bottom edge, which cuts its descenders, and the upright y-axis title can extend past the left edge ([tree/phyloTree/grid.js#L449](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/tree/phyloTree/grid.js#L449))
- **Clock regression text** ([tree/phyloTree/renderers.ts#L403](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/tree/phyloTree/renderers.ts#L403)): the rate estimate is placed at a fixed offset and can extend past the tree in a narrow viewer

**Patch** (in `layouts.ts`, `labels.js`, `grid.js`, `renderers.ts`, `change.ts` and `types.ts` of `src/components/tree/phyloTree/`): measures labels with the font of the tree, widens the margin on the root side just enough for the visible branch labels (at most a quarter of the tree width, and hides a label that still does not fit), extends the clip area over that margin and keeps its edge on the tip side, sizes the tip side from the labels of the visible tips, recomputes the layout when the branch labels change, aligns, hides or moves grid and axis labels to keep them whole, and centers the rate estimate and sets it smaller where it is wider than the tree. `packages/app-ui/src/auspice/__tests__/test_tree_clip.test.ts` covers the clip area in TreeTime.

**Upstream pull requests**: one per problem of the list above.

**Upstream test**: lay out a small tree with a fixed font measurement stub, and assert that the left margin covers the widest visible branch label (at most a quarter of the tree width), that the tip side margin has room for the measured width of the widest visible tip label, and that each x-axis label lies inside the SVG width. Oracle: the label box must lie inside the SVG box.

**Manual check**: in the rectangular, clock and scatter layouts at two widths, with a zoomed clade and filters, no label is cut at the edge of the SVG.

### Scatterplot axis titles

Auspice gives an axis of a branch length the title of that branch length: "Date", "Divergence" or "Mutations" (by the values on the axis), or the number of mutations of a gene. In the scatterplot layout it tests the labels of the axis variables (such as "Divergence" or "Mutation counts: nuc") instead of the variables (`div`, `mutationCount:nuc`), so the test never matches and the axes show the option labels ([tree/phyloTree/grid.js#L416-L424](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/tree/phyloTree/grid.js#L416-L424)). A divergence axis therefore reads "Divergence" also when its values are mutations, unlike the same branch length in the other layouts. The branch for the y axis also guesses the title from the x axis.

**Patch**: the scatterplot axis titles test the axis variables (`scatterVariables.x`, `scatterVariables.y`) and guess from the scale of their own axis.

### Resize animation

When the SVG of a tree changes size, `change()` maps the tree to the new size with the usual transition ([tree/phyloTree/change.ts#L342-L345](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/tree/phyloTree/change.ts#L342-L345)). The SVG takes its new size at once, so the transition starts from positions computed for the old size and draws the tree out of place until it ends. The tree view of the TreeTime apps changes the tree size whenever the window or the sidebar changes width, the panel layout changes, or the tree header moves to its own row.

**Patch**: sets the transition time to 0 when the SVG size has changed.

## Sidebar

### Date range slider under React 19

The slider of the "Date Range" control renders its track, its handles and its bars with string refs: `ref={'handle' + i}` ([controls/slider.js#L677](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/controls/slider.js#L677)), `ref={'bar' + i}` ([controls/slider.js#L735](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/controls/slider.js#L735)) and `ref="slider"` ([controls/slider.js#L804](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/controls/slider.js#L804)). React 19 removed string refs and throws "Expected ref to be a function, an object returned by React.createRef(), or undefined/null" when it renders such an element, so the whole tree view fails as soon as the sidebar shows the date range of a dated tree. The TreeTime apps run React 19, because Auspice runs in-process with the app; Auspice itself declares React 16. Nothing reads the refs: the slider computes its positions from fixed lengths.

**Patch**: removes the string refs.

### Keyboard, names, and toggle height

- **Keyboard**: Auspice hides the checkbox of each toggle with `display: none` ([controls/toggle.js#L17-L19](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/controls/toggle.js#L17-L19)), so the keyboard skips all toggles (such as "Show all labels" and the entropy panel toggle). Panel section headers ([controls/panelHeader.tsx#L45-L49](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/controls/panelHeader.tsx#L45-L49)) and the buttons of filter badges ([info/filterBadge.js#L109-L117](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/info/filterBadge.js#L109-L117)) react to clicks only
- **Names**: selects (including the geographic resolution select of the map and the Branch Length select, [controls/choose-metric.tsx#L81](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/controls/choose-metric.tsx#L81)), panel toggles and filter badge buttons have no accessible names
- **Toggle height on border-box pages**: a toggle container has a fixed height of 21 px ([controls/toggle.js#L6-L10](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/controls/toggle.js#L6-L10)), and some toggles add padding through their `style` prop. The Tailwind base styles of the TreeTime apps size every box as `border-box`, so the padding shrinks the toggle instead of adding space, and the toggle label overlaps the next control, for example "Show all labels" over "Tip Labels"

**Patch**: the checkbox of a toggle stays in place, invisible and focusable, with a focus ring on the slider; a disabled toggle has `aria-disabled`; panel headers and filter badge buttons react to Enter and Space; the controls get names; and the toggle container keeps `content-box` sizing.

## Map

### Map mounted again

The tree view mounts the map when the user turns it on in the sidebar, and unmounts it when the user turns it off or leaves the result. The map component assumes that it is mounted once per page load:

- **Stale export** ([map/map.js#L105-L139](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/map/map.js#L105-L139)): the map sets `window.L.getMapSvg`, the function that the SVG download uses, only once, and the function keeps the first map instance. After the map is mounted again, the download reads the detached first map and writes an empty map
- **Crash on early unmount** ([map/map.js#L736-L739](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/map/map.js#L736-L739)): the Leaflet map is created on the first update, but `componentWillUnmount()` reads it without a check, so an unmount before that update (for example, React StrictMode's immediate remount, or a failed WebGL setup) throws `Cannot read properties of null (reading 'off')`
- **Leaked resources**: `componentWillUnmount()` removes only two event handlers. It does not remove the Leaflet map, which holds a WebGL context, nor its timers

**Patch**: each mount registers the export function of its own instance and removes it on unmount when it still belongs to that instance, and the SVG download leaves out a map that has registered no function yet. The cleanup after an unmount removes the Leaflet map and clears the timers, works when the map was never created, and runs after the current task (`this.pendingCleanup`), so that React StrictMode's immediate remount cancels it and keeps the map.

**Upstream pull request**: one commit per problem of the list above.

**Reproduction**: toggle the map panel off and on, then download the SVG (empty map before, full map after); render the map under `<StrictMode>` in a development build (TypeError before, none after); count WebGL contexts after ten toggles (growing before, constant after).

**Manual check**: toggle the map off and on, then download the SVG and check that it contains the map.

### Basemap of an http page

The map rewrites every `http://` URL of its basemap style to `https://` before MapLibre requests it ([map/map.js#L551-L559](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/map/map.js#L551-L559)), so that tile URLs of providers such as Mapbox, whose TileJSON lists them over http, load on an https page. The TreeTime apps serve their own Natural Earth basemap from the page's origin (`mapTiles` extension in `packages/app-ui/src/auspice/extensions.ts`). On a page served over http, such as the dev server or `just serve` on localhost, the rewrite sends the requests to `https://localhost:<port>`, which no server answers, and the map shows no land, borders or labels.

**Patch**: a URL of the page's own origin keeps its scheme, and other http URLs are still upgraded.

**Reproduction**: a style JSON served by the page's own http origin (for example `auspice view` on `http://localhost:4000` with a local basemap) loads no tiles before the change and loads them after it, while a Mapbox style on an https page still gets its http tile URLs upgraded.

**Manual check**: the map of a dev server over http shows land, borders, and labels.

### Coordinates of dropped metadata

Auspice turns a dropped CSV or TSV file with `latitude` and `longitude` (or `__latitude` and `__longitude`) columns into a map of the samples. The TreeTime apps do not offer dropping metadata onto the tree, so these defects do not show in TreeTime. The patch fixes them for an upstream contribution, because they affect every Auspice viewer that accepts dropped metadata:

- **Coordinates-only files** ([actions/filesDropped/parseCsv.ts#L80-L82](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/actions/filesDropped/parseCsv.ts#L80-L82)): a file whose only columns besides the names are the coordinates is refused with "No valid columns", because the check for other columns runs before the coordinates are read
- **Merged locations** ([actions/filesDropped/parseCsv.ts#L313-L318](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/actions/filesDropped/parseCsv.ts#L313-L318)): samples are grouped by the joined strings of their coordinates, so `(1, 23)` and `(12, 3)` are one location
- **Empty cells**: an empty latitude or longitude is read as 0, so the sample is placed at `(0, 0)`
- **Missing legend placement**: the placements of the legends are computed from the panels of the dataset when it loads ([util/metadataJsonParsing.ts#L116](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/util/metadataJsonParsing.ts#L116)). When a dataset without a map gets coordinates from a dropped file ([actions/updateMetadata/updateMetadata.ts#L182-L189](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/actions/updateMetadata/updateMetadata.ts#L182-L189)), the map has no legend placement, and its legend fails with "Cannot read properties of undefined (reading 'horizontal')"

**Patch**: coordinates alone make a valid file, samples are grouped by their parsed coordinates, rows with an empty coordinate and rows of names that are not in the tree are skipped, and the metadata update adds the legend placement of a map that it makes available.

## Entropy chart

### Entropy chart under StrictMode

`componentWillUnmount()` of the entropy chart removes the chart only when the component state holds it (`if (this.state.chart)`, [entropy/index.js#L337-L341](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/entropy/index.js#L337-L341)). `setUp()` draws the chart first and stores it later with `this.setState({chart})` ([entropy/index.js#L207-L211](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/entropy/index.js#L207-L211)). All three TreeTime app shells render `StrictMode` (`packages/app-web/src/main.tsx`, `packages/app-web2/src/main.tsx`, `packages/app-desktop/renderer/main.tsx`), which mounts, unmounts and mounts each component again in development builds. At the simulated unmount the state does not hold the chart yet, so the cleanup is skipped, and the second mount draws a second chart over the first in the same SVG. A probe with the React 19.3 development build and a class component that draws in `componentDidMount()` and then calls `setState()` showed this order.

**Patch**: `componentWillUnmount()` stops the visibility observer and removes everything under the chart's SVG element, whatever the state holds. Alternative for the upstream review: store the chart on the instance (`this.chart`) before the first draw, so that `destroy()` always finds it.

**Reproduction**: render `<StrictMode>` around the entropy panel in a development build and count the bar groups under the panel's SVG element (two sets before the change, one after it). Oracle: React's documented StrictMode behavior.

**Manual check**: in a dev server, the entropy panel shows one set of bars after a view switch.

### Entropy axis ticks

Auspice asks d3 for 16 ticks on the main genome axis of the entropy chart and 20 on the navigation axis below it, whatever the chart width ([entropy/entropyD3.js#L627-L630](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/entropy/entropyD3.js#L627-L630)). In a narrow viewer, the labels (such as "28,000") run into each other and cannot be read.

**Patch**: each axis asks for one tick per 60 px of its width (`minPxPerAxisTick`, `tickCount(scale, max)`), at least 2 and at most the numbers above.

**Reproduction**: screenshots of a narrow entropy panel (for example 400 px wide), where the labels overlap before the change and are separate after it.

**Manual check**: the entropy panel at a narrow and a wide viewer width.

## Download

### SVG download

The SVG download, which the "Download" menu of the tree view offers as "Figure (SVG)", writes each panel ([download/helperFunctions.js#L429](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/download/helperFunctions.js#L429)) as a nested `<svg>` of the panel's size, with `overflow="hidden"` and a `<clipPath>` of the panel's box ([download/helperFunctions.js#L570-L582](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/download/helperFunctions.js#L570-L582)):

- Tree labels that extend past the tree panel, such as long tip labels or axis labels at its edge, are cut off in the downloaded image, although the page shows them
- The entropy chart computes its bars only while it is on screen. Below the fold, the downloaded image shows the chart without bars
- Text that follows an inline element on the same line, such as the words after the link of the map attribution, starts one space too far left, because the line keeps the space before it and an SVG `<text>` drops leading spaces ([download/domToSvg.js#L106](https://github.com/nextstrain/auspice/blob/db211cc6b44296d92529844502a95a3e68710449/src/components/download/domToSvg.js#L106))

**Patch**: the download measures the labels of each tree panel and records the box of the panel and its labels, drops labels that are anchored outside the panel and never visible on screen, gives such a panel `overflow="visible"` and a clip path of that box (the nested viewport clips at the panel edge even when the clip path is larger), widens the image with a `viewBox` that holds the boxes, computes the entropy bars before writing the image when the chart has none, and starts each line of HTML text at its first visible character. `packages/app-ui/src/auspice/__tests__/test_svg_text.test.ts` covers the text lines in TreeTime.
