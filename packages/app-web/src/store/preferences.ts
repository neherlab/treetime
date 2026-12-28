import type { UiSettings, UiTheme } from "@neherlab/app-contracts";
import { create } from "zustand";

type StoredPreferences = Pick<UiSettings, "theme" | "sidebar_width" | "show_web_build_memory_warning">;

interface PreferencesState {
  preferences: StoredPreferences;
}

interface PreferencesActions {
  load: (preferences: StoredPreferences) => void;
  setTheme: (theme: UiTheme) => void;
  setSidebarWidth: (width: number) => void;
  setBuildMemoryWarning: (show: boolean) => void;
}

export const usePreferencesStore = create<PreferencesState & PreferencesActions>()((set) => ({
  preferences: {},
  load: (preferences) => {
    set({ preferences });
  },
  setTheme: (theme) => {
    set(({ preferences }) => ({ preferences: { ...preferences, theme } }));
  },
  setSidebarWidth: (width) => {
    set(({ preferences }) => ({ preferences: { ...preferences, sidebar_width: width } }));
  },
  setBuildMemoryWarning: (show) => {
    set(({ preferences }) => ({ preferences: { ...preferences, show_web_build_memory_warning: show } }));
  },
}));
