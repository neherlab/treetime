import { errorMessage, type IndexedDataset } from "@neherlab/app-contracts";
import { runsList } from "@neherlab/app-contracts/client";
import {
  Command,
  CommandCollection,
  CommandDialog,
  CommandEmpty,
  CommandGroup,
  CommandGroupLabel,
  CommandInput,
  CommandItem,
  CommandList,
} from "@neherlab/design/ui/command";
import { useToastManager } from "@neherlab/design/ui/toast";
import { useNavigate } from "@tanstack/react-router";
import { useCallback, useMemo, useRef, useState } from "react";

import { appConfigs, type AppConfig } from "../analysis/exampleData";
import { useExamplesDownloadStatus, useStartExamplesDownload } from "../analysis/ExamplesDownload";
import { examplesDownloadView } from "../analysis/examplesDownloadView";
import { settingFieldId } from "../analysis/fieldIds";
import { useDatasetLoader, useExampleConfigLoader, useExampleIndex } from "../analysis/useExampleData";
import { useApi } from "../api/hooks";
import { useBrowserBackend } from "../browser-backend";
import { MEMORY_WARNING_COMMAND } from "../buildMemory/buildMemory";
import { nextTheme } from "../chrome/ThemeCycleButton";
import { useHost } from "../host-context";
import { useThemeChoice } from "../preferences/useThemeChoice";
import { commandSettings } from "../settings/catalog";
import { useDraftStore } from "../store/draft";
import { usePreferencesStore } from "../store/preferences";
import { useShellStore } from "../store/shell";
import {
  datasetPaletteItems,
  matchingPaletteItems,
  type PaletteGroup,
  type PaletteItem,
  paletteGroups,
  paletteItem,
} from "./paletteItems";
import { changedFlags, listedRuns } from "./runList";

export function CommandPalette() {
  const open = useShellStore((state) => state.paletteOpen);
  const setOpen = useShellStore((state) => state.setPaletteOpen);
  const focusTarget = useRef<string | undefined>(undefined);

  const onOpenChange = useCallback(
    (next: boolean) => {
      if (next) {
        focusTarget.current = undefined;
      }

      setOpen(next);
    },
    [setOpen],
  );

  const finalFocus = useCallback(
    () => (focusTarget.current === undefined ? true : (document.getElementById(focusTarget.current) ?? true)),
    [],
  );

  const choose = useCallback(
    async (item: PaletteItem) => {
      focusTarget.current = item.focusId;

      if (item.focusId === undefined) {
        setOpen(false);
        await item.run();
      } else {
        await item.run();
        setOpen(false);
      }
    },
    [setOpen],
  );

  return (
    <CommandDialog
      open={open}
      onOpenChange={onOpenChange}
      title="Search"
      description="Search runs, settings, examples and actions"
      className="sm:max-w-2xl"
      finalFocus={finalFocus}
    >
      {open && <PaletteBody choose={choose} />}
    </CommandDialog>
  );
}

function PaletteBody({ choose }: { choose: (item: PaletteItem) => Promise<void> }) {
  const items = usePaletteItems();
  const [query, setQuery] = useState("");
  const groups = useMemo(() => paletteGroups(items), [items]);
  const filteredGroups = useMemo(() => paletteGroups(matchingPaletteItems(items, query)), [items, query]);

  return (
    <Command
      items={groups}
      filteredItems={filteredGroups}
      value={query}
      onValueChange={setQuery}
      itemToStringValue={itemTitle}
    >
      <CommandInput placeholder="Search runs, settings, examples" aria-label="Search" />
      <CommandEmpty>Nothing matches.</CommandEmpty>
      <CommandList className="max-h-[min(60vh,32rem)]">
        {(group: PaletteGroup) => (
          <CommandGroup key={group.kind} items={group.items}>
            <CommandGroupLabel>{`${group.kind}s`}</CommandGroupLabel>
            <CommandCollection>
              {(item: PaletteItem) => <PaletteEntry key={item.id} item={item} choose={choose} />}
            </CommandCollection>
          </CommandGroup>
        )}
      </CommandList>
    </Command>
  );
}

function PaletteEntry({ item, choose }: { item: PaletteItem; choose: (item: PaletteItem) => Promise<void> }) {
  const onClick = useCallback(() => void choose(item), [choose, item]);

  return (
    <CommandItem value={item} onClick={onClick} className="items-start">
      <span className="grid min-w-0 gap-0.5">
        <span className="truncate">{item.title}</span>
        {item.description !== "" && (
          <span className="text-muted-foreground line-clamp-1 text-xs">{item.description}</span>
        )}
      </span>
    </CommandItem>
  );
}

function itemTitle(item: PaletteItem): string {
  return item.title;
}

function usePaletteItems(): PaletteItem[] {
  const navigate = useNavigate();
  const { data: runList } = useApi((context) => runsList(context));
  const { data: examples } = useExampleIndex();
  const command = useDraftStore((state) => state.draft.command);
  const compareIds = useShellStore((state) => state.compareIds);
  const setWorkspaceOpen = useShellStore((state) => state.setWorkspaceOpen);
  const host = useHost();
  const { theme, chooseTheme } = useThemeChoice();
  const inBrowser = useBrowserBackend() !== null;
  const showMemoryWarning = usePreferencesStore((state) => state.preferences.show_web_build_memory_warning !== false);
  const setBuildMemoryWarning = usePreferencesStore((state) => state.setBuildMemoryWarning);
  const loadExampleConfig = useExampleConfigLoader();
  const loadExampleDataset = useDatasetLoader();
  const toasts = useToastManager();
  const downloadStatus = useExamplesDownloadStatus(host !== null);
  const { mutate: startDownload } = useStartExamplesDownload();

  const loadExample = useCallback(
    async (config: AppConfig) => {
      if (examples === undefined) {
        return;
      }

      try {
        const result = await loadExampleConfig(examples, config);

        if (!result.loaded) {
          toasts.add({ title: `${config.path} cannot be loaded`, description: result.messages.join("; ") });
        }
      } catch (error: unknown) {
        toasts.add({ title: `${config.path} cannot be loaded`, description: errorMessage(error) });
      }
    },
    [examples, loadExampleConfig, toasts],
  );

  const loadDataset = useCallback(
    async (dataset: IndexedDataset) => {
      if (examples === undefined) {
        return;
      }

      try {
        await loadExampleDataset(examples, dataset, command);
      } catch (error: unknown) {
        toasts.add({ title: `${dataset.name} cannot be loaded`, description: errorMessage(error) });
      }
    },
    [command, examples, loadExampleDataset, toasts],
  );

  return useMemo(() => {
    const items: PaletteItem[] = [
      paletteItem("Action", "action-new", "New analysis", "", () => navigate({ to: "/new" })),
      paletteItem("Action", "action-theme", "Change theme", "System, light or dark", () =>
        chooseTheme(nextTheme(theme)),
      ),
    ];

    if (inBrowser) {
      items.push(
        paletteItem(
          "Action",
          "action-build-memory-warning",
          MEMORY_WARNING_COMMAND,
          showMemoryWarning ? "On: select to turn it off" : "Off: select to turn it on",
          () => setBuildMemoryWarning(!showMemoryWarning),
        ),
      );
    }

    if (host !== null) {
      items.push(
        paletteItem("Action", "action-runs-folder", "Change runs folder", "Where TreeTime keeps the runs", () =>
          setWorkspaceOpen(true),
        ),
      );
    }

    const [first, second] = compareIds;

    if (first !== undefined && second !== undefined) {
      items.push(
        paletteItem("Action", "action-compare", "Compare selected runs", "", () =>
          navigate({ to: "/compare/$a/$b", params: { a: first, b: second } }),
        ),
      );
    }

    for (const run of listedRuns(runList?.runs ?? [], "", null)) {
      items.push(
        paletteItem(
          "Run",
          `run-${run.id}`,
          run.title,
          [commandSettings(run.command).title, ...changedFlags(run)].join("  "),
          () => navigate({ to: "/runs/$id/results", params: { id: run.id } }),
        ),
      );
    }

    for (const spec of commandSettings(command).settings) {
      if (spec.role !== "output") {
        items.push(
          paletteItem(
            "Setting",
            `setting-${spec.key}`,
            `${spec.label}  ${spec.flag}`,
            spec.help,
            () => {
              useDraftStore.getState().update({ view: "all", search: spec.key, changed_only: false });

              return navigate({ to: "/new" });
            },
            settingFieldId(spec.key),
          ),
        );
      }
    }

    items.push(...datasetPaletteItems(examples?.index?.datasets ?? [], command, loadDataset));

    for (const config of appConfigs(examples)) {
      items.push(
        paletteItem("Example", `example-${config.path}`, config.title, config.path, () => loadExample(config)),
      );
    }

    if (examplesDownloadView(examples, downloadStatus).kind !== "hidden") {
      items.push(
        paletteItem(
          "Example",
          "example-download",
          "Download examples",
          "Example datasets and configs of this TreeTime release",
          () => {
            startDownload(undefined, {
              onError: (error) => {
                toasts.add({ title: "The download cannot start", description: errorMessage(error) });
              },
            });
            toasts.add({
              title: "Downloading the example datasets",
              description: "The Example datasets panel of a new analysis shows the progress.",
            });
          },
        ),
      );
    }

    return items;
  }, [
    chooseTheme,
    command,
    compareIds,
    downloadStatus,
    examples,
    host,
    inBrowser,
    loadDataset,
    loadExample,
    navigate,
    runList,
    setBuildMemoryWarning,
    setWorkspaceOpen,
    showMemoryWarning,
    startDownload,
    theme,
    toasts,
  ]);
}
