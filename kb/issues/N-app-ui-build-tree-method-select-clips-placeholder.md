# Build tree method select clips "Choose a method" placeholder

In the Build tree (`build`) settings form at 1440 px viewport width, the closed Tree builder `<select>` clips its placeholder `"Choose a method"` to `"Choose a met"` on both the web app (`app-web2`) and the Electron desktop app (`app-desktop`).

## Cause

- `fn TreeBuilderControl()` in `packages/app-ui/src/analysis/SettingControl.tsx#L190-L215` sets `prompt: "Choose a method"` (`#L198`), which `fn EnumEditor()` (`#L288-L321`) renders as the empty `<NativeSelectOption>` via `fn unsetText()` (`#L772-L778`)
- `fn MainSettings()` in `packages/app-ui/src/analysis/MainSettings.tsx#L175-L195` renders `build` main settings (including `tree_builder`) through `fn SimpleRow()` (`#L454-L468`), which passes `className="max-w-72"` to `fn Control()` (`#L464`)
- `fn Control()` in `packages/app-ui/src/analysis/MainSettings.tsx#L526-L532` merges `cn("w-32", className)` (`#L530`), producing `w-32 max-w-72` (fixed `8rem` / 128 px) on `NativeSelect` (`packages/design/src/ui/native-select.tsx#L9-L29`) and overriding the wrapper's default `w-fit`. Inside the wrapper, the `<select>` uses `w-full pr-8 pl-2.5 text-sm` (`#L19`), leaving about 86 px of text width before the chevron icon
- By comparison, `fn ModelRow()` (`packages/app-ui/src/analysis/MainSettings.tsx#L438`) passes `className="w-auto"` to override `w-32`

## Fix direction

Allow select controls rendered through `SimpleRow` (or `TreeBuilderControl` / `EnumEditor`) to size to their option labels up to `max-w-72` (for example with `w-auto` or `w-fit` instead of the fixed `w-32`), while preserving compact widths on numeric and short-text controls in `MainSettings`.
