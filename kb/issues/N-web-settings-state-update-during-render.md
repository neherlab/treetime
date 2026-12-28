# React reports a state update during render in the settings panel

When the "Tree building" group of "All settings" opened in the development build of the web app, with the example config "Time tree on a tree that CMAPLE builds from the alignment (ebola/362)" loaded, the console showed the React warning "Cannot update a component while rendering a different component", with `SettingField` (`packages/app-web/src/analysis/SettingField.tsx`) and `ValueControl` (`packages/app-web/src/analysis/SettingControl.tsx`) in the component stack.

> [!IMPORTANT]
> **Investigation required.** Seen once and not reproduced. Open the group again in the development build with the console open, find the component that sets state of another component during its render, and check whether other groups show the same warning.

## Fix direction

Move the state update out of the render, into an event handler or an effect of the component that owns the state.
